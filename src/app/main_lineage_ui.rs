//! Main lineage workspace rendering helpers.
//!
//! Presents engine-owned sequence and analysis records in the project overview,
//! lineage graph/table, and lineage dialogs. Context actions bind inspection and
//! existing setup/viewer routes to the clicked item; they do not run new biology.

use super::*;

#[derive(Clone)]
struct LineageContextSubject {
    engine: std::sync::Weak<RwLock<GentleEngine>>,
    node_id: Option<String>,
}

fn lineage_column_spacing(layers: usize, zoom: f32, viewport: f32) -> (f32, f32) {
    let gaps = layers.saturating_sub(1) as f32;
    let left = 80.0 * zoom;
    let right = (260.0 * zoom).max(160.0);
    let pitch = (300.0 * zoom).max((viewport - left - right) / gaps.max(1.0));
    (pitch, (left + gaps * pitch + right).max(viewport))
}

const LINEAGE_DIVIDER_HEIGHT: f32 = 12.0;

fn lineage_id_cell(ui: &mut Ui, id: &str) {
    ui.add(egui::Label::new(egui::RichText::new(id).monospace())
        .truncate().show_tooltip_when_elided(false))
        .on_hover_ui(|ui| {
            ui.set_max_width((ui.ctx().content_rect().width() - 48.0).clamp(64.0, 480.0));
            ui.add(egui::Label::new(egui::RichText::new(id).monospace()).wrap());
        });
}

fn lineage_glyph_half_width(row: &LineageRow) -> f32 {
    match row.kind {
        LineageNodeKind::Analysis if GENtleApp::is_lineage_operation_hub(row) => 37.0,
        LineageNodeKind::Analysis => 31.0,
        LineageNodeKind::Macro => 32.0,
        LineageNodeKind::Arrangement => 28.0,
        LineageNodeKind::Sequence => 16.0,
    }
}

fn lineage_name_offset(row: &LineageRow) -> f32 {
    let glyph = lineage_glyph_half_width(row);
    let right = if row.retrieval_descriptor.is_some() {
        glyph.max(30.0)
    } else {
        glyph
    };
    right + 6.0
}

fn lineage_single_line(
    painter: &egui::Painter,
    text: String,
    font: egui::FontId,
    color: egui::Color32,
    width: f32,
) -> Arc<egui::Galley> {
    let mut job = egui::text::LayoutJob::simple_singleline(text, font, color);
    job.wrap = egui::text::TextWrapping::truncate_at_width(width);
    painter.layout_job(job)
}

#[derive(Clone, Copy)]
struct LineagePanels {
    containers: bool,
    arrangements: bool,
}

impl LineagePanels {
    fn both(self) -> bool {
        self.containers && self.arrangements
    }

    fn visible(self) -> bool {
        self.containers || self.arrangements
    }

    fn lower_minimum(self) -> f32 {
        if self.both() { 160.0 } else { 120.0 }
    }

    fn heights(self, available: f32, spacing: f32, split: f32) -> (f32, f32) {
        if !self.visible() {
            return (available.max(LINEAGE_MAIN_TOP_PANEL_MIN_HEIGHT), 0.0);
        }
        // Each populated lower pane adds a handle with spacing on both sides.
        let dividers = if self.both() { 2.0 } else { 1.0 };
        let budget = available - dividers * (LINEAGE_DIVIDER_HEIGHT + 2.0 * spacing);
        let (top, lower, _) = GENtleApp::normalized_lineage_panel_heights(budget, split);
        let total = (top + lower).max(LINEAGE_MAIN_TOP_PANEL_MIN_HEIGHT + self.lower_minimum());
        let top = top.min(total - self.lower_minimum());
        (top, total - top)
    }
}

fn lineage_divider(ui: &mut Ui, hint: String) -> egui::Response {
    let response = ui
        .allocate_response(
            egui::vec2(ui.available_width().max(1.0), LINEAGE_DIVIDER_HEIGHT),
            egui::Sense::click_and_drag(),
        )
        .on_hover_cursor(egui::CursorIcon::ResizeVertical)
        .on_hover_text(hint);
    let rect = response.rect;
    let color = if response.hovered() || response.dragged() {
        ui.visuals().selection.stroke.color
    } else {
        ui.visuals().widgets.noninteractive.bg_stroke.color
    };
    ui.painter()
        .hline(rect.x_range(), rect.center().y, (1.0, color));
    ui.painter().rect_filled(
        egui::Rect::from_center_size(rect.center(), egui::vec2(36.0, 4.0)),
        2.0,
        color,
    );
    response
}

#[cfg(any(test, feature = "gui-test-support"))]
fn clipped_semantic_interaction_rect(
    interaction_rect: egui::Rect,
    clip_rect: egui::Rect,
) -> Option<egui::Rect> {
    let clipped = interaction_rect.intersect(clip_rect);
    clipped.is_positive().then_some(clipped)
}

fn container_pool_export_readiness(
    kind: &str,
    member_count: usize,
    declared_contents_exclusive: bool,
) -> Result<(), &'static str> {
    if kind == "Selection" {
        Err("Pool export requires a physical singleton or pool, not an in-silico selection")
    } else if !declared_contents_exclusive {
        Err("Pool export requires declared exhaustive container contents")
    } else if member_count == 0 {
        Err("Pool export requires at least one container member")
    } else {
        Ok(())
    }
}

impl GENtleApp {
    pub(super) fn append_protein_evidence_lineage_rows(
        engine: &GentleEngine,
        rows: &mut Vec<LineageRow>,
    ) {
        let mut push = |provider: &str, entry_id: String, accession: String, created_at, length| {
            let artifact_id = format!("{provider}:{entry_id}");
            rows.push(LineageRow {
                kind: LineageNodeKind::Analysis,
                node_id: format!("analysis:protein_evidence:{artifact_id}"),
                seq_id: String::new(),
                display_name: format!("{provider} {accession}"),
                origin: "Protein evidence".into(),
                created_by_op: "-".into(),
                created_at,
                parents: vec![],
                length,
                circular: false,
                pool_size: 0,
                pool_members: vec![],
                arrangement_id: None,
                arrangement_mode: None,
                lane_container_ids: vec![],
                ladders: vec![],
                genome_anchor_summary: None,
                genome_anchor_display: None,
                is_full_genome_sequence: false,
                retrieval_descriptor: None,
                analysis_kind: Some(LineageAnalysisKind::ProteinEvidence),
                analysis_artifact_id: Some(artifact_id),
                analysis_reference_seq_id: None,
                analysis_mode: None,
                analysis_status: None,
                analysis_point_count: None,
                analysis_bin_count: None,
                analysis_read_count: None,
                analysis_trace_count: None,
                analysis_target_count: None,
                analysis_variant_count: None,
                macro_instance_id: None,
                macro_routine_id: None,
                macro_template_name: None,
                macro_status: None,
                macro_status_message: None,
                macro_op_ids: vec![],
                macro_inputs: vec![],
                macro_outputs: vec![],
            });
        };
        for entry in engine.list_uniprot_entries() {
            push("UniProt", entry.entry_id, entry.accession, entry.imported_at_unix_ms, entry.sequence_length);
        }
        for entry in engine.list_ensembl_protein_entries() {
            push("Ensembl", entry.entry_id, entry.protein_id, entry.imported_at_unix_ms, entry.sequence_length);
        }
    }

    pub(super) fn render_lineage_node_rename_window(
        &mut self,
        ctx: &egui::Context,
        persist_workspace_after_frame: &mut bool,
    ) {
        let Some(target_node_id) = self.lineage_node_rename_target_id.clone() else {
            return;
        };
        let mut open = true;
        let mut apply_clicked = false;
        let spec = crate::egui_compat::ModalWindowSpec::new(
            "Rename Leaf Node",
            egui::Id::unique(("rename_leaf_node_modal", target_node_id.clone())),
        )
        .default_size(Vec2::new(420.0, 120.0));
        crate::egui_compat::show_modal_window(ctx, &spec, &mut open, |ui| {
            help_topics::button(ui, help_topics::HelpTopic::EditLeaf);
            ui.monospace(format!("node: {}", target_node_id));
            ui.horizontal(|ui| {
                ui.label("new_name");
                ui.text_edit_singleline(&mut self.lineage_node_rename_text)
                    .on_hover_text("Display name shown in lineage graph/table");
            });
            ui.horizontal(|ui| {
                if ui
                    .button("Apply")
                    .on_hover_text("Apply leaf-node rename")
                    .clicked()
                {
                    apply_clicked = true;
                }
                if ui
                    .button("Cancel")
                    .on_hover_text("Close rename window without changes")
                    .clicked()
                {
                    self.lineage_node_rename_target_id = None;
                    self.lineage_node_rename_text.clear();
                }
            });
        });
        if !open {
            self.lineage_node_rename_target_id = None;
            self.lineage_node_rename_text.clear();
            return;
        }
        if apply_clicked {
            let rename_text = self.lineage_node_rename_text.clone();
            self.lineage_group_status =
                match self.rename_leaf_lineage_node(&target_node_id, &rename_text) {
                    Ok(status) => {
                        *persist_workspace_after_frame = true;
                        self.lineage_node_rename_target_id = None;
                        self.lineage_node_rename_text.clear();
                        status
                    }
                    Err(err) => err,
                };
        }
    }

    pub(super) fn render_lineage_node_remove_confirm_window(
        &mut self,
        ctx: &egui::Context,
        persist_workspace_after_frame: &mut bool,
    ) {
        let Some(target_node_id) = self.lineage_node_remove_target_id.clone() else {
            return;
        };
        let seq_id_hint = {
            let engine = self.engine.read().unwrap();
            let state = engine.state();
            state
                .lineage
                .nodes
                .get(&target_node_id)
                .map(|node| node.seq_id.clone())
                .unwrap_or_else(|| "-".to_string())
        };
        let mut open = true;
        let mut remove_clicked = false;
        let spec = crate::egui_compat::ModalWindowSpec::new(
            "Remove Leaf Node",
            egui::Id::unique(("remove_leaf_node_modal", target_node_id.clone())),
        )
        .default_size(Vec2::new(460.0, 130.0));
        crate::egui_compat::show_modal_window(ctx, &spec, &mut open, |ui| {
            help_topics::button(ui, help_topics::HelpTopic::EditLeaf);
            ui.colored_label(
                egui::Color32::from_rgb(150, 20, 20),
                "This action removes the sequence/node from the current project.",
            );
            ui.monospace(format!("node: {}", target_node_id));
            ui.monospace(format!("sequence: {}", seq_id_hint));
            ui.horizontal(|ui| {
                if ui
                    .button("Remove")
                    .on_hover_text("Confirm removal of this leaf node")
                    .clicked()
                {
                    remove_clicked = true;
                }
                if ui
                    .button("Cancel")
                    .on_hover_text("Cancel removal")
                    .clicked()
                {
                    self.lineage_node_remove_target_id = None;
                }
            });
        });
        if !open {
            self.lineage_node_remove_target_id = None;
            return;
        }
        if remove_clicked {
            self.lineage_group_status = match self.remove_leaf_lineage_node(&target_node_id) {
                Ok(status) => {
                    *persist_workspace_after_frame = true;
                    self.lineage_node_remove_target_id = None;
                    status
                }
                Err(err) => err,
            };
        }
    }

    pub(super) fn normalized_lineage_panel_heights(
        total_available_height: f32,
        preferred_split_fraction: f32,
    ) -> (f32, f32, f32) {
        let min_graph_height = LINEAGE_MAIN_TOP_PANEL_MIN_HEIGHT;
        let min_container_height = 120.0;
        let min_total_height = min_graph_height + min_container_height;
        let total_height = if total_available_height.is_finite() {
            total_available_height.clamp(min_total_height, 4000.0)
        } else {
            min_total_height
        };
        let clamped_split = preferred_split_fraction.clamp(0.2, 0.9);
        let graph_height = (total_height * clamped_split)
            .clamp(min_graph_height, total_height - min_container_height);
        let container_height = (total_height - graph_height)
            .clamp(min_container_height, total_height - min_graph_height);
        let realized_split = (graph_height / total_height.max(1.0)).clamp(0.2, 0.9);
        (graph_height, container_height, realized_split)
    }

    pub(super) fn normalized_lineage_container_subpanel_heights(
        total_available_height: f32,
        preferred_split_fraction: f32,
    ) -> (f32, f32, f32) {
        let min_containers_height = 80.0;
        let min_arrangements_height = 80.0;
        let min_total_height = min_containers_height + min_arrangements_height;
        let total_height = if total_available_height.is_finite() {
            total_available_height.clamp(min_total_height, 2400.0)
        } else {
            min_total_height
        };
        let clamped_split = preferred_split_fraction.clamp(0.2, 0.8);
        let containers_height = (total_height * clamped_split).clamp(
            min_containers_height,
            total_height - min_arrangements_height,
        );
        let arrangements_height = (total_height - containers_height).clamp(
            min_arrangements_height,
            total_height - min_containers_height,
        );
        let realized_split = (containers_height / total_height.max(1.0)).clamp(0.2, 0.8);
        (containers_height, arrangements_height, realized_split)
    }

    pub(super) fn infer_lineage_analysis_kind_from_row(
        row: &LineageRow,
    ) -> Option<LineageAnalysisKind> {
        if let Some(kind) = row.analysis_kind {
            return Some(kind);
        }
        if row.node_id.starts_with("analysis:dotplot:")
            || row.origin.eq_ignore_ascii_case("dotplot")
        {
            return Some(LineageAnalysisKind::Dotplot);
        }
        if row.node_id.starts_with("analysis:flex:")
            || row.node_id.starts_with("analysis:flexibility:")
            || row.origin.eq_ignore_ascii_case("flexibilitytrack")
        {
            return Some(LineageAnalysisKind::FlexibilityTrack);
        }
        if row.node_id.starts_with("analysis:rna_reads:")
            || row.node_id.starts_with("analysis:rna_read:")
            || row.origin.eq_ignore_ascii_case("rnareadinterpretation")
        {
            return Some(LineageAnalysisKind::RnaReadInterpretation);
        }
        if row.node_id.starts_with("analysis:primer:")
            || row.origin.eq_ignore_ascii_case("primerdesign")
        {
            return Some(LineageAnalysisKind::PrimerDesign);
        }
        if row.node_id.starts_with("analysis:primer_specificity:")
            || row.origin.eq_ignore_ascii_case("primerspecificity")
        {
            return Some(LineageAnalysisKind::PrimerSpecificity);
        }
        if row.node_id.starts_with("analysis:qpcr:")
            || row.origin.eq_ignore_ascii_case("qpcrdesign")
        {
            return Some(LineageAnalysisKind::QpcrDesign);
        }
        if row.node_id.starts_with("analysis:restriction_cloning_pcr:")
            || row
                .origin
                .eq_ignore_ascii_case("restrictioncloningpcrhandoff")
        {
            return Some(LineageAnalysisKind::RestrictionCloningPcrHandoff);
        }
        if row.node_id.starts_with("analysis:protein_derive:")
            || row.node_id.starts_with("analysis:protein_derivation:")
            || row.origin.eq_ignore_ascii_case("proteinderivation")
        {
            return Some(LineageAnalysisKind::ProteinDerivation);
        }
        if row.node_id.starts_with("analysis:reverse_translate:")
            || row.node_id.starts_with("analysis:reverse_translation:")
            || row.origin.eq_ignore_ascii_case("reversetranslation")
        {
            return Some(LineageAnalysisKind::ReverseTranslation);
        }
        if row.node_id.starts_with("analysis:construct_reasoning:")
            || row.node_id.starts_with("analysis:reasoning:")
            || row.origin.eq_ignore_ascii_case("constructreasoning")
        {
            return Some(LineageAnalysisKind::ConstructReasoning);
        }
        if row.node_id.starts_with("analysis:uniprot:")
            || row.node_id.starts_with("analysis:uniprot_projection:")
            || row.origin.eq_ignore_ascii_case("uniprotprojection")
        {
            return Some(LineageAnalysisKind::UniprotProjection);
        }
        if row.node_id.starts_with("analysis:seq_confirm:")
            || row.node_id.starts_with("analysis:sequencing_confirmation:")
            || row.origin.eq_ignore_ascii_case("sequencingconfirmation")
        {
            return Some(LineageAnalysisKind::SequencingConfirmation);
        }
        None
    }

    pub(super) fn infer_lineage_analysis_artifact_id_from_row(row: &LineageRow) -> Option<String> {
        if let Some(artifact_id) = row
            .analysis_artifact_id
            .as_deref()
            .map(str::trim)
            .filter(|id| !id.is_empty())
        {
            return Some(artifact_id.to_string());
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:dotplot:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:flex:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:flexibility:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:rna_reads:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:rna_read:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:primer:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:primer_specificity:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:qpcr:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row
            .node_id
            .strip_prefix("analysis:restriction_cloning_pcr:")
        {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:protein_derive:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:protein_derivation:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:reverse_translate:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:reverse_translation:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:construct_reasoning:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:reasoning:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:uniprot:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:uniprot_projection:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row.node_id.strip_prefix("analysis:seq_confirm:") {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        if let Some(rest) = row
            .node_id
            .strip_prefix("analysis:sequencing_confirmation:")
        {
            let id = rest.trim();
            if !id.is_empty() {
                return Some(id.to_string());
            }
        }
        let display_name = row.display_name.trim();
        if !display_name.is_empty() {
            return Some(display_name.to_string());
        }
        None
    }

    pub(super) fn lineage_analysis_open_payload(
        row: &LineageRow,
    ) -> Option<(LineageAnalysisKind, String, String)> {
        let kind = Self::infer_lineage_analysis_kind_from_row(row)?;
        let artifact_id = Self::infer_lineage_analysis_artifact_id_from_row(row)?;
        Some((kind, row.seq_id.clone(), artifact_id))
    }

    /// Retain the context-clicked node while the pointer moves into its popup.
    /// Resolve it from current visible rows; a closed/replaced project never supplies a fallback.
    pub(super) fn lineage_context_row(
        &self,
        response: &egui::Response,
        rows: &[LineageRow],
        clicked_row: Option<&LineageRow>,
    ) -> Option<LineageRow> {
        let id = response.id.with("lineage_context_subject");
        if response.secondary_clicked() {
            response.ctx.data_mut(|data| {
                data.insert_temp(
                    id,
                    LineageContextSubject {
                        engine: Arc::downgrade(&self.engine),
                        node_id: clicked_row.map(|row| row.node_id.clone()),
                    },
                )
            });
        }
        let subject = response
            .ctx
            .data(|data| data.get_temp::<LineageContextSubject>(id))?;
        if !response.secondary_clicked() && !response.context_menu_opened() {
            response
                .ctx
                .data_mut(|data| data.remove::<LineageContextSubject>(id));
            return None;
        }
        if !subject.engine.ptr_eq(&Arc::downgrade(&self.engine)) {
            return None;
        }
        let node_id = subject.node_id?;
        rows.iter().find(|row| row.node_id == node_id).cloned()
    }

    /// Read only the clicked sequence's kind; unrelated selection is never a binding.
    pub(super) fn lineage_context_pcr_readiness(&self, seq_id: &str) -> ActionReadiness {
        match self.engine.try_read() {
            Ok(engine) => match engine.sequence_kind(seq_id) {
                Some("dna") => ActionReadiness::Ready,
                Some(kind) => ActionReadiness::NeedsInput {
                    detail: format!(
                        "'{seq_id}' is {kind}; PCR Designer needs DNA, not an RNA or protein sequence."
                    ),
                },
                None => ActionReadiness::Blocked {
                    detail: format!(
                        "Sequence '{seq_id}' is no longer in the project; refresh the project view."
                    ),
                },
            },
            Err(_) => ActionReadiness::Checking {
                detail: "Project is busy; try again".into(),
            },
        }
    }

    /// Offer inspection and existing launchers for this exact lineage item.
    pub(super) fn render_lineage_item_context_actions(&mut self, ui: &mut Ui, row: &LineageRow) {
        ui.set_max_width(420.0);
        ui.add(
            egui::Label::new(
                egui::RichText::new(format!(
                    "{}: {}",
                    Self::lineage_node_kind_label(row.kind),
                    row.display_name,
                ))
                .strong(),
            )
            .wrap(),
        );
        ui.add(egui::Label::new(format!("ID: {}", Self::lineage_row_primary_id(row))).wrap());
        if ui.button("Inspect node details")
            .on_hover_text("Select this item to show its sequence/report details and provenance in the project view")
            .clicked()
        {
            self.lineage_graph_selected_node_id = Some(row.node_id.clone());
            ui.close();
            return;
        }
        match row.kind {
            LineageNodeKind::Sequence if row.pool_size > 1 => {
                if ui.button("Open pool")
                    .on_hover_text("Open the existing multi-molecule view for this pool; no members are combined or changed")
                    .clicked()
                {
                    self.open_pool_window(&row.seq_id, row.pool_members.clone());
                    ui.close();
                    return;
                }
            }
            LineageNodeKind::Sequence => {
                if ui.button("Open related Molecular Workflow")
                    .on_hover_text("Resolve saved molecular workflows by explicit project-record bindings; a chooser appears when several handoffs match")
                    .clicked()
                {
                    if !self.open_molecular_navigation_for_project_record(
                        gentle_protocol::molecular_navigation::ProjectNavigationKind::SequenceRecord,
                        &row.seq_id,
                    ) {
                        self.app_status = format!(
                            "No saved molecular workflow explicitly binds project record '{}'",
                            row.seq_id
                        );
                    }
                    ui.close();
                    return;
                }
                let is_protein = self
                    .engine
                    .try_read()
                    .is_ok_and(|engine| engine.sequence_kind(&row.seq_id) == Some("protein"));
                if is_protein {
                    ui.small("Standalone proteins have no sequence viewer yet");
                    return;
                }
                if ui.button("Open sequence")
                    .on_hover_text("Open or focus this sequence's viewer without running an analysis")
                    .clicked()
                {
                    self.open_sequence_window(&row.seq_id);
                    ui.close();
                    return;
                }
                let readiness = self.lineage_context_pcr_readiness(&row.seq_id);
                if readiness.button(ui, "PCR Designer...")
                    .on_hover_text("Open primer-pair design setup for this DNA; review the target and constraints before running")
                    .clicked()
                {
                    if let Err(reason) = self.open_pcr_design_dialog_for_seq_id(&row.seq_id) {
                        self.app_status = format!("Cannot open PCR Designer: {reason}");
                    }
                    ui.close();
                }
                if let Some(detail) = readiness.detail() {
                    ui.add(egui::Label::new(detail).wrap());
                }
            }
            LineageNodeKind::Analysis => {
                if row.node_id.starts_with("analysis:rna_panel:") || row.node_id.starts_with("gene_set:") {
                    let label = if row.node_id.starts_with("gene_set:") { "Open Gene Set Inspector" } else { "Open RNA Read Panel" };
                    if ui.button(label).clicked() {
                        self.try_open_rna_panel_graph_node(&row.node_id);
                        ui.close();
                    }
                    return;
                }
                if let Some((kind, seq_id, artifact_id)) = Self::lineage_analysis_open_payload(row) {
                    if kind == LineageAnalysisKind::RestrictionCloningPcrHandoff
                        && ui.button("Open Molecular Workflow")
                            .on_hover_text("Open the saved operation/product graph; this does not execute the handoff")
                            .clicked()
                    {
                        self.open_molecular_navigation_for_handoff(&artifact_id, None);
                        ui.close();
                        return;
                    }
                    if ui.button("Open saved analysis")
                        .on_hover_text("Inspect this saved result in its existing specialist viewer; this does not rerun the analysis")
                        .clicked()
                    {
                        self.open_lineage_analysis_artifact(kind, &seq_id, &artifact_id);
                        ui.close();
                    }
                }
            }
            LineageNodeKind::Macro | LineageNodeKind::Arrangement => {}
        }
    }

    pub(super) fn project_overview_metrics(
        rows: &[LineageRow],
        container_count: usize,
        arrangement_count: usize,
    ) -> [ProjectOverviewMetric; 5] {
        let sequence_count = rows
            .iter()
            .filter(|row| row.kind == LineageNodeKind::Sequence && row.pool_size <= 1)
            .count();
        let pool_count = rows
            .iter()
            .filter(|row| row.kind == LineageNodeKind::Sequence && row.pool_size > 1)
            .count();
        let analysis_count = rows
            .iter()
            .filter(|row| row.kind == LineageNodeKind::Analysis)
            .count();
        [
            ProjectOverviewMetric {
                label: "sequences",
                count: sequence_count,
                target: ProjectOverviewTarget::Lineage,
                hover: "Focus the lineage graph/table sequence nodes",
            },
            ProjectOverviewMetric {
                label: "pools",
                count: pool_count,
                target: ProjectOverviewTarget::Lineage,
                hover: "Focus the lineage graph/table pool nodes",
            },
            ProjectOverviewMetric {
                label: "analyses",
                count: analysis_count,
                target: ProjectOverviewTarget::Lineage,
                hover: "Focus the lineage graph/table analysis artifacts",
            },
            ProjectOverviewMetric {
                label: "containers",
                count: container_count,
                target: ProjectOverviewTarget::Containers,
                hover: "Focus the container section below the lineage view",
            },
            ProjectOverviewMetric {
                label: "arrangements",
                count: arrangement_count,
                target: ProjectOverviewTarget::Arrangements,
                hover: "Focus the arrangement section below the lineage view",
            },
        ]
    }

    pub(super) fn focus_project_overview_target(&mut self, target: ProjectOverviewTarget) {
        match target {
            ProjectOverviewTarget::Lineage => {
                self.lineage_graph_view = true;
                self.lineage_main_split_fraction = 0.78;
            }
            ProjectOverviewTarget::Containers => {
                self.lineage_panels_hidden = false;
                self.lineage_main_split_fraction = 0.36;
                self.lineage_container_arrangement_split_fraction = 0.72;
            }
            ProjectOverviewTarget::Arrangements => {
                self.lineage_panels_hidden = false;
                self.lineage_main_split_fraction = 0.36;
                self.lineage_container_arrangement_split_fraction = 0.28;
            }
        }
        self.lineage_graph_area_height = 420.0;
        self.lineage_container_area_height = 420.0;
    }

    fn render_lineage_pane_controls(&mut self, ui: &mut Ui) {
        if !self.lineage_containers.is_empty() || !self.lineage_arrangements.is_empty() {
            let toggle = self.tr(if self.lineage_panels_hidden {
                "lineage.home.show_panels"
            } else {
                "lineage.home.hide_panels"
            });
            if ui.button(toggle).clicked() {
                self.lineage_panels_hidden = !self.lineage_panels_hidden;
            }
        }
        let groups = self.tr("lineage.home.groups");
        ui.toggle_value(&mut self.lineage_groups_open, groups);
    }

    fn render_project_name(&mut self, ui: &mut Ui) {
        let name = self.current_project_display_name();
        let title = egui::Button::new((egui::RichText::new(&name).heading(), "✏"))
            .truncate()
            .frame_when_inactive(false);
        if ui
            .add(title)
            .on_hover_cursor(egui::CursorIcon::PointingHand)
            .on_hover_ui(|ui| {
                ui.set_max_width(360.0);
                ui.strong(format!("{}: {name}", self.tr("project.label")));
                if let Some(path) = &self.current_project_path {
                    ui.label(egui::RichText::new(path).weak());
                }
                ui.separator();
                let rename = format!(
                    "{} > {}",
                    self.tr("menu.file"),
                    self.tr("menu.file.rename_project")
                );
                let settings = format!(
                    "{} > {}",
                    self.tr("menu.settings"),
                    self.tr("menu.file.configuration")
                );
                ui.label(self.trf(
                    "project.rename.hover",
                    &[("rename", &rename), ("settings", &settings)],
                ));
            })
            .clicked()
        {
            self.begin_project_rename();
        }
    }

    pub(super) fn project_name_input_id() -> egui::Id {
        egui::Id::unique("project_name_input")
    }

    pub(super) fn render_project_rename_dialog(&mut self, ctx: &egui::Context) {
        let Some(mut edit) = self.project_name_edit.take() else {
            return;
        };
        let mut open = true;
        let mut apply = false;
        let mut cancel = false;
        let spec = crate::egui_compat::ModalWindowSpec::new(
            self.tr("project.name"),
            egui::Id::unique("project_name_modal"),
        )
        .default_size(egui::vec2(380.0, 120.0));
        crate::egui_compat::show_modal_window(ctx, &spec, &mut open, |ui| {
            help_topics::button(ui, help_topics::HelpTopic::RenameProject);
            let mut field = egui::TextEdit::singleline(&mut edit.draft)
                .id(Self::project_name_input_id())
                .desired_width(f32::INFINITY)
                .show(ui);
            if std::mem::take(&mut edit.select_all) {
                field.response.request_focus();
                field.state.clear_undoer();
                let selection = egui::text::CCursorRange::select_all_str(&edit.draft);
                field.state.cursor.set_char_range(Some(selection));
                field.state.store(ui.ctx(), field.response.id);
            }
            let enter =
                field.response.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
            let valid = Self::valid_project_name(&edit.draft).is_some();
            if enter && !valid {
                field.response.request_focus();
            }
            ui.label(self.tr("project.rename.hint"));
            ui.horizontal(|ui| {
                let confirm = ui.add_enabled(valid, egui::Button::new(self.tr("button.apply")));
                apply = confirm.clicked() || (valid && enter);
                cancel = ui.button(self.tr("button.cancel")).clicked()
                    || ui.input(|i| i.key_pressed(egui::Key::Escape));
            });
        });
        if open && !cancel {
            if apply {
                self.apply_project_name(&edit.draft);
            } else {
                self.project_name_edit = Some(edit);
            }
        }
    }

    fn render_lineage_header(&mut self, ui: &mut Ui) -> bool {
        let metrics = Self::project_overview_metrics(
            &self.lineage_rows,
            self.lineage_containers.len(),
            self.lineage_arrangements.len(),
        );
        let graph = self.tr("lineage.view.graph");
        let table = self.tr("lineage.view.table");
        let mut changed = false;
        ui.horizontal(|ui| {
            egui::ComboBox::from_id_salt("lineage_view")
                .selected_text(if self.lineage_graph_view {
                    &graph
                } else {
                    &table
                })
                .width(86.0)
                .show_ui(ui, |ui| {
                    changed |= ui
                        .selectable_value(&mut self.lineage_graph_view, true, graph.as_str())
                        .changed();
                    changed |= ui
                        .selectable_value(&mut self.lineage_graph_view, false, table.as_str())
                        .changed();
                })
                .response
                .on_hover_text(self.tr("lineage.description"));

            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let narrow = ui.available_width() < 500.0;
                if !narrow {
                    self.render_lineage_pane_controls(ui);
                    ui.separator();
                }

                // Reserve part of the row for the project name, even in a long translation.
                let captions = metrics.map(|metric| {
                    let label = match metric.target {
                        ProjectOverviewTarget::Containers => self.tr("lineage.containers.heading"),
                        ProjectOverviewTarget::Arrangements => {
                            self.tr("lineage.arrangements.heading")
                        }
                        ProjectOverviewTarget::Lineage => {
                            self.tr(&format!("lineage.home.{}", metric.label))
                        }
                    };
                    format!("{label} {}", metric.count)
                });
                let button_font = egui::TextStyle::Button.resolve(ui.style());
                let counts_width: f32 = captions
                    .iter()
                    .map(|caption| {
                        let width = ui
                            .painter()
                            .layout_no_wrap(
                                caption.clone(),
                                button_font.clone(),
                                ui.visuals().text_color(),
                            )
                            .size()
                            .x;
                        width + 2.0 * ui.spacing().button_padding.x + ui.spacing().item_spacing.x
                    })
                    .sum();
                let mut target = None;
                if !narrow && ui.available_width() >= counts_width + 150.0 {
                    for (metric, caption) in metrics.iter().zip(&captions).rev() {
                        if ui
                            .add_enabled(
                                metric.count > 0,
                                egui::Button::new(caption.as_str()).frame(false),
                            )
                            .on_hover_text(metric.hover)
                            .clicked()
                        {
                            target = Some(*metric);
                        }
                    }
                } else {
                    ui.menu_button(format!("{} ▾", self.tr("lineage.home.overview")), |ui| {
                        for (metric, caption) in metrics.iter().zip(&captions) {
                            if ui
                                .add_enabled(metric.count > 0, egui::Button::new(caption.as_str()))
                                .on_hover_text(metric.hover)
                                .clicked()
                            {
                                target = Some(*metric);
                                ui.close();
                            }
                        }
                        if narrow {
                            ui.separator();
                            self.render_lineage_pane_controls(ui);
                        }
                    });
                }
                if let Some(metric) = target {
                    self.focus_project_overview_target(metric.target);
                    self.app_status = format!("Focused project overview: {}", metric.label);
                    changed = true;
                }
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    self.render_project_name(ui);
                });
            });
        });
        changed
    }

    fn render_lineage_graph_toolbar(
        &mut self,
        ui: &mut Ui,
        zoom: &mut f32,
        compact: &mut bool,
        persist: &mut bool,
    ) -> bool {
        let mut fit = false;
        ui.horizontal_wrapped(|ui| {
            if self
                .track_hover_status(
                    ui.button("−").on_hover_text(self.tr("lineage.home.zoom_out")),
                    "Lineage Graph > Zoom Out",
                )
                .clicked()
            {
                *zoom = (*zoom / 1.15).clamp(0.35, 4.0);
            }
            ui.add(
                egui::Slider::new(zoom, 0.35..=4.0)
                    .logarithmic(true)
                    .show_value(false),
            )
            .on_hover_text(self.tr("lineage.home.zoom_percent"));
            if self
                .track_hover_status(
                    ui.button("+").on_hover_text(self.tr("lineage.home.zoom_in")),
                    "Lineage Graph > Zoom In",
                )
                .clicked()
            {
                *zoom = (*zoom * 1.15).clamp(0.35, 4.0);
            }
            ui.add(
                egui::DragValue::new(zoom)
                    .speed(0.01)
                    .range(0.35..=4.0)
                    .custom_formatter(|n, _| format!("{:.0}%", n * 100.0))
                    .custom_parser(|s| {
                        s.trim()
                            .trim_end_matches('%')
                            .parse::<f64>()
                            .ok()
                            .map(|n| n / 100.0)
                    }),
            )
            .on_hover_text(self.tr("lineage.home.zoom_percent"));
            if self
                .track_hover_status(
                    ui.button("1:1").on_hover_text(self.tr("lineage.home.zoom_reset")),
                    "Lineage Graph > Zoom Reset",
                )
                .clicked()
            {
                *zoom = 1.0;
            }
            fit = self
                .track_hover_status(
                    ui.button(self.tr("lineage.home.fit"))
                        .on_hover_text(self.tr("lineage.home.fit_hint")),
                    "Lineage Graph > Fit",
                )
                .clicked();
            ui.separator();
            ui.checkbox(compact, self.tr("lineage.home.compact"))
                .on_hover_text(self.tr("lineage.home.compact_hint"));
            if self
                .track_hover_status(
                    ui.button(self.tr("lineage.home.reset_layout"))
                        .on_hover_text(self.tr("lineage.home.reset_hint")),
                    "Lineage Graph > Reset Layout",
                )
                .clicked()
            {
                self.lineage_graph_node_offsets.clear();
                self.lineage_graph_drag_origin = None;
                self.lineage_graph_pan_origin = None;
                *persist = true;
            }
            ui.menu_button(self.tr("lineage.home.legend"), |ui| {
                let palette = SciencePalette::default();
                for (symbol, color, label) in [
                    ("●", palette.sequence_node, "lineage.home.single"),
                    ("◆", palette.pool_node, "lineage.home.pool"),
                    ("▭", palette.macro_node, "lineage.home.macro"),
                    ("▭", palette.arrangement_node, "lineage.home.arrangement"),
                    ("▣", palette.retrieval_node, "lineage.home.retrieval"),
                    ("◻", palette.node_group, "lineage.home.group"),
                ] {
                    ui.horizontal(|ui| {
                        ui.colored_label(color, symbol);
                        ui.label(self.tr(label));
                    });
                }
                ui.separator();
                ui.label(self.tr("lineage.home.zoom_hint"));
                ui.label(self.tr("lineage.home.pan_hint"));
                ui.label(self.tr("lineage.home.move_hint"));
            });
        });
        fit
    }

    fn render_empty_lineage_graph(&self, ui: &mut Ui, viewport: egui::Rect) -> egui::Response {
        let mut home = ui.new_child(
            egui::UiBuilder::new()
                .id_salt("lineage_home_empty")
                .max_rect(viewport)
                .layout(egui::Layout::top_down(egui::Align::Center)),
        );
        home.add_space(((viewport.height() - 150.0) * 0.5).max(0.0));
        home.heading(self.tr("lineage.home.edit_sequences"));
        home.add_space(4.0);
        let open_sequence = home
            .add(
                egui::Button::new(self.tr("menu.file.open_sequence"))
                    .min_size(egui::vec2(160.0, 32.0)),
            )
            .on_hover_text(self.tr("menu.file.open_sequence.hover"));

        home.add_space(16.0);
        home.strong(self.tr("lineage.home.empty"));
        let file = self.tr("menu.file");
        for key in ["menu.file.open_project", "menu.file.open_tutorial_project"] {
            home.label(format!("{file} > {}", self.tr(key)));
        }
        open_sequence
    }

    pub(super) fn render_main_lineage(&mut self, ui: &mut Ui) {
        self.refresh_lineage_cache_if_needed();
        let mut workflow_click = None;
        self.molecular_navigation.project_hover = None;

        if self.render_lineage_header(ui) {
            self.persist_lineage_graph_workspace_to_state();
        }

        let mut request_open_sequence = false;
        let mut open_seq: Option<String> = None;
        let mut open_pool: Option<(String, Vec<String>)> = None;
        let mut open_lineage_analysis: Option<(LineageAnalysisKind, String, String)> = None;
        let mut open_lineage_retrieval: Option<LineageRetrievalDescriptor> = None;
        let mut open_lane_containers: Option<Vec<String>> = None;
        let mut export_container_gel: Option<(String, Vec<String>)> = None;
        let mut export_container_pool: Option<String> = None;
        let mut set_container_exclusivity: Option<(String, bool)> = None;
        let mut export_arrangement_gel: Option<(String, String)> = None;
        let mut open_arrangement_gel_preview: Option<String> = None;
        let mut export_lineage_dotplot_svg: Option<(String, String, Option<String>)> = None;
        let mut request_export_lineage_svg = false;
        let mut inspect_gibson_operation: Option<String> = None;
        let mut reopen_gibson_from_operation: Option<String> = None;
        let mut reopen_pcr_from_operation: Option<String> = None;
        let mut select_candidate_from: Option<String> = None;
        let mut graph_zoom = self.lineage_graph_zoom.clamp(0.35, 4.0);
        let mut graph_area_height = self
            .lineage_graph_area_height
            .clamp(LINEAGE_MAIN_TOP_PANEL_MIN_HEIGHT, 2400.0);
        let mut container_area_height = self.lineage_container_area_height.clamp(120.0, 1600.0);
        let mut container_arrangement_split_fraction = self
            .lineage_container_arrangement_split_fraction
            .clamp(0.2, 0.8);
        let mut graph_scroll_offset = Vec2::new(
            if self.lineage_graph_scroll_offset.x.is_finite() {
                self.lineage_graph_scroll_offset.x.max(0.0)
            } else {
                0.0
            },
            if self.lineage_graph_scroll_offset.y.is_finite() {
                self.lineage_graph_scroll_offset.y.max(0.0)
            } else {
                0.0
            },
        );
        let mut graph_compact_labels = self.lineage_graph_compact_labels;
        let mut persist_workspace_after_frame = false;
        let valid_lineage_node_ids: HashSet<String> = self
            .lineage_rows
            .iter()
            .map(|row| row.node_id.clone())
            .collect();
        self.lineage_group_marked_nodes
            .retain(|node_id| valid_lineage_node_ids.contains(node_id));
        let mut sanitized_groups =
            Self::sanitize_lineage_node_groups(&self.lineage_node_groups, &valid_lineage_node_ids);
        if sanitized_groups != self.lineage_node_groups {
            self.lineage_node_groups = sanitized_groups.clone();
            if self
                .lineage_group_form_editing_id
                .as_ref()
                .is_some_and(|group_id| {
                    !self
                        .lineage_node_groups
                        .iter()
                        .any(|group| &group.group_id == group_id)
                })
            {
                self.lineage_group_form_editing_id = None;
            }
            persist_workspace_after_frame = true;
        }

        let panels = LineagePanels {
            containers: !self.lineage_panels_hidden && !self.lineage_containers.is_empty(),
            arrangements: !self.lineage_panels_hidden && !self.lineage_arrangements.is_empty(),
        };
        let request_fit = self.lineage_graph_view
            && self.render_lineage_graph_toolbar(
                ui,
                &mut graph_zoom,
                &mut graph_compact_labels,
                &mut persist_workspace_after_frame,
            );
        if request_fit {
            graph_scroll_offset = Vec2::ZERO;
            self.lineage_graph_pan_origin = None;
        }
        egui::ScrollArea::both()
            .id_salt("lineage_main_scroll")
            .auto_shrink([false, false])
            .scroll_source(egui::containers::scroll_area::ScrollSource {
                drag: egui::containers::scroll_area::DragScroll::Never,
                ..Default::default()
            })
            .show(ui, |ui| {
                scroll_input_policy::apply_scrollarea_keyboard_navigation(
                    ui,
                    scroll_input_policy::DEFAULT_SCROLLAREA_KEYBOARD_STEP,
                );
                if self.lineage_groups_open {
                    ui.separator();
                    ui.small(
                        "Group lineage nodes into disjoint sets. Members are shown indented in table view and can collapse to the representative node in graph view.",
                    );
                    if self.lineage_group_marked_nodes.is_empty() {
                        ui.small("Marked nodes: none");
                    } else {
                        let mut marked = self
                            .lineage_group_marked_nodes
                            .iter()
                            .cloned()
                            .collect::<Vec<_>>();
                        marked.sort();
                        ui.horizontal_wrapped(|ui| {
                            ui.small(format!("Marked nodes ({})", marked.len()));
                            ui.monospace(marked.join(", "));
                            if ui
                                .small_button("Clear marked")
                                .on_hover_text("Clear marked candidate nodes for grouping")
                                .clicked()
                            {
                                self.lineage_group_marked_nodes.clear();
                                self.lineage_group_status = "Cleared marked nodes".to_string();
                            }
                        });
                    }
                    if !self.lineage_group_status.trim().is_empty() {
                        ui.small(self.lineage_group_status.clone());
                    }
                    if self.lineage_node_groups.is_empty() {
                        ui.small("No node groups yet.");
                    } else {
                        egui::Grid::new("lineage_node_groups_grid")
                            .striped(true)
                            .min_col_width(48.0)
                            .show(ui, |ui| {
                                ui.strong("Collapse");
                                ui.strong("Group");
                                ui.strong("Representative");
                                ui.strong("Members");
                                ui.strong("Actions");
                                ui.end_row();
                                let mut edit_group_id: Option<String> = None;
                                let mut delete_group_id: Option<String> = None;
                                for group in &mut self.lineage_node_groups {
                                    if ui.checkbox(&mut group.collapsed, "").changed() {
                                        persist_workspace_after_frame = true;
                                    }
                                    ui.label(format!("{} ({})", group.label, group.group_id));
                                    ui.monospace(group.representative_node_id.clone());
                                    ui.monospace(group.member_node_ids.join(", "));
                                    ui.horizontal(|ui| {
                                        if ui
                                            .small_button("Edit")
                                            .on_hover_text("Edit this node group")
                                            .clicked()
                                        {
                                            edit_group_id = Some(group.group_id.clone());
                                        }
                                        if ui
                                            .small_button("Delete")
                                            .on_hover_text("Delete this node group")
                                            .clicked()
                                        {
                                            delete_group_id = Some(group.group_id.clone());
                                        }
                                    });
                                    ui.end_row();
                                }
                                if let Some(group_id) = edit_group_id
                                    && let Some(group) = self
                                        .lineage_node_groups
                                        .iter()
                                        .find(|group| group.group_id == group_id)
                                    {
                                        self.lineage_group_form_editing_id =
                                            Some(group.group_id.clone());
                                        self.lineage_group_form_label = group.label.clone();
                                        self.lineage_group_form_representative =
                                            group.representative_node_id.clone();
                                        self.lineage_group_form_members =
                                            group.member_node_ids.join(", ");
                                        self.lineage_group_status =
                                            format!("Editing group '{}'", group.label);
                                    }
                                if let Some(group_id) = delete_group_id {
                                    let before = self.lineage_node_groups.len();
                                    self.lineage_node_groups
                                        .retain(|group| group.group_id != group_id);
                                    if self.lineage_node_groups.len() != before {
                                        if self
                                            .lineage_group_form_editing_id
                                            .as_ref()
                                            .is_some_and(|editing_id| editing_id == &group_id)
                                        {
                                            self.lineage_group_form_editing_id = None;
                                        }
                                        self.lineage_group_status =
                                            format!("Deleted group '{group_id}'");
                                        persist_workspace_after_frame = true;
                                    }
                                }
                            });
                    }
                    ui.separator();
                    let editing = self.lineage_group_form_editing_id.is_some();
                    ui.label(if editing {
                        "Edit node group"
                    } else {
                        "Create node group"
                    });
                    ui.horizontal(|ui| {
                        ui.label("Label");
                        ui.text_edit_singleline(&mut self.lineage_group_form_label);
                    });
                    ui.horizontal(|ui| {
                        ui.label("Representative");
                        ui.text_edit_singleline(&mut self.lineage_group_form_representative);
                        if ui
                            .small_button("Use selected")
                            .on_hover_text("Use currently selected graph node as representative")
                            .clicked()
                            && let Some(selected_node_id) = &self.lineage_graph_selected_node_id {
                                self.lineage_group_form_representative = selected_node_id.clone();
                            }
                    });
                    ui.horizontal(|ui| {
                        ui.label("Members");
                        ui.text_edit_singleline(&mut self.lineage_group_form_members);
                    });
                    ui.small(
                        "Members: comma/space/newline separated node ids (representative excluded).",
                    );
                    ui.horizontal(|ui| {
                        let save_label = if editing { "Apply Group" } else { "Add Group" };
                        if ui.button(save_label).clicked() {
                            match self.apply_lineage_group_form(&valid_lineage_node_ids) {
                                Ok(status) => {
                                    self.lineage_group_status = status;
                                    persist_workspace_after_frame = true;
                                }
                                Err(err) => {
                                    self.lineage_group_status = err;
                                }
                            }
                        }
                        if ui.button("Clear Form").clicked() {
                            self.lineage_group_form_editing_id = None;
                            self.lineage_group_form_label.clear();
                            self.lineage_group_form_members.clear();
                            self.lineage_group_form_representative.clear();
                            self.lineage_group_status.clear();
                            self.lineage_group_marked_nodes.clear();
                        }
                    });
                    ui.separator();
                }

                sanitized_groups = Self::sanitize_lineage_node_groups(
                    &self.lineage_node_groups,
                    &valid_lineage_node_ids,
                );
                if sanitized_groups != self.lineage_node_groups {
                    self.lineage_node_groups = sanitized_groups.clone();
                    persist_workspace_after_frame = true;
                }
                let lineage_groups = self.lineage_node_groups.clone();
                let projection_cache = self.cached_lineage_graph_projection(&lineage_groups);
                let graph_rows = &projection_cache.source_rows;
                let graph_edges = &projection_cache.source_edges;
                let graph_op_label_by_id = &projection_cache.source_op_label_by_id;
                let (group_by_id, node_to_group_id) = Self::lineage_node_group_maps(&lineage_groups);
                let collapsed_group_badges = Self::lineage_collapsed_group_hidden_op_badges(
                    &graph_edges,
                    &lineage_groups,
                    &graph_op_label_by_id,
                );
                let table_entries = Self::build_lineage_table_entries(&graph_rows, &lineage_groups);
                let graph_view_rows = projection_cache.rows.as_slice();
                let graph_view_edges = projection_cache.edges.as_slice();
                let graph_view_op_label_by_id = &projection_cache.op_label_by_id;
                let leaf_node_ids = Self::lineage_leaf_node_ids(&graph_rows, &graph_edges);
                let visible_node_ids: HashSet<String> = graph_view_rows
                    .iter()
                    .map(|row| row.node_id.clone())
                    .collect();
                if let Some(selected_node_id) = self.lineage_graph_selected_node_id.clone()
                    && !visible_node_ids.contains(&selected_node_id) {
                        let remapped = node_to_group_id
                            .get(&selected_node_id)
                            .and_then(|group_id| group_by_id.get(group_id))
                            .map(|group| group.representative_node_id.clone());
                        self.lineage_graph_selected_node_id = remapped;
                    }
                (graph_area_height, container_area_height) = panels.heights(
                    ui.available_height(), ui.spacing().item_spacing.y, self.lineage_main_split_fraction,
                );

                if self.lineage_graph_view {
            if self.lineage_graph_offsets_synced_stamp != self.lineage_cache_stamp {
                let offset_count_before = self.lineage_graph_node_offsets.len();
                let active_node_ids = graph_rows
                    .iter()
                    .map(|row| row.node_id.clone())
                    .collect::<std::collections::HashSet<_>>();
                self.lineage_graph_node_offsets
                    .retain(|node_id, _| active_node_ids.contains(node_id));
                if self
                    .lineage_graph_drag_origin
                    .as_ref()
                    .is_some_and(|(node_id, _)| !active_node_ids.contains(node_id))
                {
                    self.lineage_graph_drag_origin = None;
                }
                if self
                    .lineage_graph_pan_origin
                    .as_ref()
                    .is_some_and(|_| active_node_ids.is_empty())
                {
                    self.lineage_graph_pan_origin = None;
                }
                if self
                    .lineage_graph_selected_node_id
                    .as_ref()
                    .is_some_and(|node_id| !active_node_ids.contains(node_id))
                {
                    self.lineage_graph_selected_node_id = None;
                }
                if self.lineage_graph_node_offsets.len() != offset_count_before {
                    persist_workspace_after_frame = true;
                }
                self.lineage_graph_offsets_synced_stamp = self.lineage_cache_stamp;
            }
            let rows = graph_view_rows;
            let lineage_edges = graph_view_edges;
            let op_label_by_id = graph_view_op_label_by_id;
            let graph_panel_width = ui.available_width().max(1.0);
            let graph_panel_height = graph_area_height.max(LINEAGE_MAIN_TOP_PANEL_MIN_HEIGHT);
            ui.allocate_ui_with_layout(
                egui::vec2(graph_panel_width, graph_panel_height),
                egui::Layout::top_down(egui::Align::Min),
                |ui| {
                    ui.set_max_width(graph_panel_width);
                    let dark_mode = ui.visuals().dark_mode;
                    theme::canvas_frame(dark_mode).show(ui, |ui| {
                        let graph_canvas_viewport_width = ui.available_width().max(1.0);
                        let graph_canvas_viewport_height = ui.available_height().max(1.0);
                        let graph_scroll_output = egui::ScrollArea::both()
                        .id_salt("lineage_graph_scroll")
                        .auto_shrink([false, false])
                        .scroll_offset(graph_scroll_offset)
                        .scroll_source(egui::containers::scroll_area::ScrollSource {
                            drag: egui::containers::scroll_area::DragScroll::Never,
                            ..Default::default()
                        })
                        .max_height(ui.available_height())
                        .show(ui, |ui| {
                            let layout_by_node = &projection_cache.layout_by_node;
                            let layer_count = projection_cache.layer_count;
                            let max_nodes_in_layer = projection_cache.max_nodes_in_layer;
                            let base_width = layer_count.saturating_sub(1) as f32 * 300.0 + 340.0;
                            let top_inset = if lineage_groups.is_empty() { 48.0 } else { 80.0 };
                            let row_pitch = if graph_compact_labels && max_nodes_in_layer > 6 { 72.0 } else { 110.0 };
                            let last_rank_y = max_nodes_in_layer.saturating_sub(1) as f32 * row_pitch;
                            let base_height = top_inset + last_rank_y + 64.0;
                            if request_fit {
                                let fit_x = (graph_canvas_viewport_width - 24.0).max(1.0) / base_width;
                                let fit_y = (graph_canvas_viewport_height - 24.0).max(1.0) / base_height;
                                graph_zoom = fit_x.min(fit_y).clamp(0.35, 4.0);
                            }
                            let (column_pitch, width) = lineage_column_spacing(
                                layer_count,
                                graph_zoom,
                                graph_canvas_viewport_width,
                            );
                            // Saved offsets are screen distances, not scaled layer positions.
                            let mut above = 0.0_f32;
                            let mut below = 0.0_f32;
                            for (id, offset) in &self.lineage_graph_node_offsets {
                                if let Some((_, rank)) = layout_by_node.get(id) {
                                    let y = *rank as f32 * row_pitch * graph_zoom + offset.y;
                                    above = above.max(-y);
                                    below = below.max(y - last_rank_y * graph_zoom);
                                }
                            }
                            let height = (base_height * graph_zoom + above + below)
                                .max(graph_canvas_viewport_height);
                            let (resp, painter) = ui.allocate_painter(
                                Vec2::new(width, height),
                                egui::Sense::click_and_drag(),
                            );
                            let mut graph_wheel_intent = WheelIntent::None;
                            if resp.hovered() {
                                let (wheel_delta, modifiers) =
                                    ui.input(|i| (i.smooth_scroll_delta, i.modifiers));
                                graph_wheel_intent = scroll_input_policy::lineage_graph_wheel_intent(
                                    wheel_delta,
                                    modifiers,
                                );
                                if let WheelIntent::Zoom { direction, amount } = graph_wheel_intent
                                {
                                    let signed_amount = if direction == ZoomDirection::In {
                                        amount
                                    } else {
                                        -amount
                                    };
                                    let factor = (1.0 + signed_amount * 0.0015).clamp(0.8, 1.25);
                                    graph_zoom = (graph_zoom * factor).clamp(0.35, 4.0);
                                }
                                if !ui.ctx().egui_wants_keyboard_input() {
                                    let keyboard_pan_delta = ui.input(|i| {
                                        scroll_input_policy::canvas_keyboard_pan_delta(
                                            i,
                                            scroll_input_policy::DEFAULT_CANVAS_PAN_STEP,
                                        )
                                    });
                                    if keyboard_pan_delta != Vec2::ZERO {
                                        graph_scroll_offset.x =
                                            (graph_scroll_offset.x + keyboard_pan_delta.x).max(0.0);
                                        graph_scroll_offset.y =
                                            (graph_scroll_offset.y + keyboard_pan_delta.y).max(0.0);
                                    }
                                    let zoom_steps =
                                        ui.input(scroll_input_policy::canvas_keyboard_zoom_steps);
                                    if zoom_steps != 0 {
                                        for _ in 0..zoom_steps.unsigned_abs() {
                                            graph_zoom = if zoom_steps > 0 {
                                                (graph_zoom * 1.12).clamp(0.35, 4.0)
                                            } else {
                                                (graph_zoom / 1.12).clamp(0.35, 4.0)
                                            };
                                        }
                                    }
                                }
                            }
                            let simplify_labels = graph_compact_labels;
                            let edge_label_stride = if simplify_labels {
                                if lineage_edges.len() > 180 {
                                    4
                                } else if lineage_edges.len() > 120 {
                                    3
                                } else if lineage_edges.len() > 60 {
                                    2
                                } else {
                                    1
                                }
                            } else {
                                1
                            };
                            let rect = resp.rect;
                            if rows.is_empty() && !panels.visible() && ui.is_rect_visible(rect) {
                                let viewport = rect.intersect(painter.clip_rect());
                                request_open_sequence = self
                                    .render_empty_lineage_graph(ui, viewport)
                                    .clicked();
                            }
                            let edge_stroke_width = (1.0 * graph_zoom).clamp(1.0, 2.5);
                            let node_id_font_size = (10.0 * graph_zoom).clamp(8.0, 15.0);
                            let op_font_size = if simplify_labels {
                                (9.0 * graph_zoom).clamp(8.0, 14.0)
                            } else {
                                (10.0 * graph_zoom).clamp(9.0, 16.0)
                            };
                            let name_font_size = if simplify_labels {
                                (11.0 * graph_zoom).clamp(9.0, 15.0)
                            } else {
                                (12.0 * graph_zoom).clamp(10.0, 18.0)
                            };
                            let details_font_size = (10.0 * graph_zoom).clamp(9.0, 15.0);
                            let node_radius = 16.0 * graph_zoom;
                            let mut pos_by_node: HashMap<String, Pos2> = HashMap::new();
                            for (fallback_rank, row) in rows.iter().enumerate() {
                                let (layer, rank) = layout_by_node
                                    .get(&row.node_id)
                                    .copied()
                                    .unwrap_or((0, fallback_rank));
                                let manual_offset = self
                                    .lineage_graph_node_offsets
                                    .get(&row.node_id)
                                    .copied()
                                    .unwrap_or(Vec2::ZERO);
                                let x = rect.left()
                                    + 80.0 * graph_zoom + layer as f32 * column_pitch
                                    + manual_offset.x;
                                let y = rect.top()
                                    + (top_inset + rank as f32 * row_pitch) * graph_zoom + above
                                    + manual_offset.y;
                                pos_by_node.insert(row.node_id.clone(), Pos2::new(x, y));
                            }
                            for group in &lineage_groups {
                                let mut group_nodes: Vec<String> =
                                    Vec::with_capacity(group.member_node_ids.len() + 1);
                                group_nodes.push(group.representative_node_id.clone());
                                group_nodes.extend(group.member_node_ids.clone());
                                let mut bounds: Option<egui::Rect> = None;
                                let mut visible_nodes = 0usize;
                                for node_id in group_nodes {
                                    let Some(pos) = pos_by_node.get(&node_id).copied() else {
                                        continue;
                                    };
                                    visible_nodes += 1;
                                    let glyph_rect = egui::Rect::from_center_size(
                                        pos,
                                        Vec2::new(52.0 * graph_zoom, 42.0 * graph_zoom),
                                    );
                                    bounds = Some(if let Some(existing) = bounds {
                                        existing.union(glyph_rect)
                                    } else {
                                        glyph_rect
                                    });
                                }
                                let Some(mut bounds) = bounds else {
                                    continue;
                                };
                                bounds = bounds.expand(24.0 * graph_zoom);
                                let group_color = Self::lineage_group_color(&group.group_id);
                                painter.rect_filled(
                                    bounds,
                                    10.0 * graph_zoom,
                                    egui::Color32::from_rgba_premultiplied(
                                        group_color.r(),
                                        group_color.g(),
                                        group_color.b(),
                                        18,
                                    ),
                                );
                                painter.rect_stroke(
                                    bounds,
                                    10.0 * graph_zoom,
                                    egui::Stroke::new(
                                        (1.4_f32 * graph_zoom).clamp(1.0_f32, 2.2_f32),
                                        group_color,
                                    ),
                                    egui::StrokeKind::Inside,
                                );
                                let mut label = group.label.clone();
                                if group.collapsed {
                                    label.push_str(&format!(" (collapsed, {} hidden)", group.member_node_ids.len()));
                                } else {
                                    label.push_str(&format!(" ({visible_nodes} node(s))"));
                                }
                                painter.text(
                                    Pos2::new(bounds.left() + 8.0 * graph_zoom, bounds.top() - 2.0 * graph_zoom),
                                    egui::Align2::LEFT_BOTTOM,
                                    label,
                                    egui::FontId::proportional((10.0 * graph_zoom).clamp(9.0, 14.0)),
                                    group_color,
                                );
                            }
                            let pointer = resp.interact_pointer_pos();
                            let name_color = ui.visuals().strong_text_color();
                            // Use the same truncated text and bounds for painting and hit testing.
                            let node_name = |row: &LineageRow, pos: Pos2| {
                                let dx = lineage_name_offset(row);
                                let width = if simplify_labels {
                                    (column_pitch * 0.5 - dx * graph_zoom - 12.0)
                                        .min(rect.right() - pos.x - dx * graph_zoom - 8.0)
                                        .max(24.0)
                                } else {
                                    f32::INFINITY
                                };
                                let galley = lineage_single_line(
                                    &painter, row.display_name.clone(),
                                    egui::FontId::proportional(name_font_size), name_color, width,
                                );
                                let anchor = pos + Vec2::new(dx * graph_zoom, -4.0 * graph_zoom - galley.size().y);
                                (anchor, galley)
                            };
                            let is_node_hit = |row: &LineageRow, pointer: Pos2| -> bool {
                                let Some(pos) = pos_by_node.get(&row.node_id).copied() else {
                                    return false;
                                };
                                let glyph_hit = match row.kind {
                                    LineageNodeKind::Arrangement => egui::Rect::from_center_size(
                                        pos,
                                        Vec2::new(56.0 * graph_zoom, 28.0 * graph_zoom),
                                    )
                                    .contains(pointer),
                                    LineageNodeKind::Macro => egui::Rect::from_center_size(
                                        pos,
                                        Vec2::new(64.0 * graph_zoom, 30.0 * graph_zoom),
                                    )
                                    .contains(pointer),
                                    LineageNodeKind::Analysis => egui::Rect::from_center_size(
                                        pos,
                                        if Self::is_lineage_operation_hub(row) {
                                            Vec2::new(74.0 * graph_zoom, 30.0 * graph_zoom)
                                        } else {
                                            Vec2::new(62.0 * graph_zoom, 28.0 * graph_zoom)
                                        },
                                    )
                                    .contains(pointer),
                                    LineageNodeKind::Sequence if row.pool_size > 1 => {
                                        egui::Rect::from_center_size(
                                            pos,
                                            Vec2::new(34.0 * graph_zoom, 28.0 * graph_zoom),
                                        )
                                        .contains(pointer)
                                    }
                                    LineageNodeKind::Sequence => pointer.distance(pos) <= 19.0 * graph_zoom,
                                };
                                if glyph_hit {
                                    return true;
                                }
                                let (anchor, galley) = node_name(row, pos);
                                let name_rect = egui::Rect::from_min_size(anchor, galley.size())
                                    .expand(3.0 * graph_zoom);
                                if name_rect.contains(pointer) {
                                    return true;
                                }
                                if !simplify_labels {
                                    let detail_text = match row.kind {
                                        LineageNodeKind::Arrangement => {
                                            let ladders = if row.ladders.is_empty() {
                                                "auto".to_string()
                                            } else {
                                                row.ladders.join(" + ")
                                            };
                                            format!(
                                                "{} lane(s) | mode={} | ladders={}",
                                                row.lane_container_ids.len(),
                                                row.arrangement_mode
                                                    .as_deref()
                                                    .unwrap_or("Serial")
                                                    .to_lowercase(),
                                                ladders
                                            )
                                        }
                                        LineageNodeKind::Macro => format!(
                                            "ops={} | template={} | status={}",
                                            row.macro_op_ids.len(),
                                            row.macro_template_name
                                                .as_deref()
                                                .unwrap_or("-"),
                                            row.macro_status.as_deref().unwrap_or("ok")
                                        ),
                                        LineageNodeKind::Analysis => {
                                            if Self::is_lineage_operation_hub(row) {
                                                format!("operation={}", row.created_by_op)
                                            } else {
                                                let artifact_id = row
                                                    .analysis_artifact_id
                                                    .as_deref()
                                                    .unwrap_or(&row.display_name);
                                                let mode = row.analysis_mode.as_deref().unwrap_or("-");
                                                match row.analysis_kind {
                                                    Some(LineageAnalysisKind::Dotplot) => format!(
                                                        "{} | mode={} | provenance={} | points={}",
                                                        artifact_id,
                                                        mode,
                                                        row.analysis_status
                                                            .as_deref()
                                                            .unwrap_or("manual (no reasoning citation)"),
                                                        row.analysis_point_count.unwrap_or(0)
                                                    ),
                                                    Some(LineageAnalysisKind::FlexibilityTrack) => {
                                                        format!(
                                                            "{} | model={} | bins={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_bin_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::RnaReadInterpretation) => {
                                                        format!(
                                                            "{} | profile={} | status={} | reads={} | seed_passed={} | aligned={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_read_count.unwrap_or(0),
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::PrimerDesign) => {
                                                        format!(
                                                            "{} | backend={} | pairs={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_target_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::PrimerSpecificity) => {
                                                        format!(
                                                            "{} | target={} | status={} | products={} | failing_off_targets={}",
                                                            artifact_id,
                                                            row.analysis_reference_seq_id
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::QpcrDesign) => {
                                                        format!(
                                                            "{} | backend={} | assays={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_target_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::RestrictionCloningPcrHandoff) => {
                                                        format!(
                                                            "{} | mode={} | status={} | vector={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_reference_seq_id
                                                                .as_deref()
                                                                .unwrap_or("-")
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::ProteinDerivation) => {
                                                        format!(
                                                            "{} | mode={} | proteins={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_target_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::ReverseTranslation) => {
                                                        format!(
                                                            "{} | profile={} | table={} | bp={} | aa={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_target_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::ConstructReasoning) => {
                                                        format!(
                                                            "{} | objective={} | evidence={} | decisions={} | candidates={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0),
                                                            row.analysis_target_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::ProteinEvidence) => {
                                                        format!("{} | protein evidence, {} aa", row.display_name, row.length)
                                                    }
                                                    Some(LineageAnalysisKind::UniprotProjection) => {
                                                        format!(
                                                            "{} | entry={} | transcripts={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_target_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::SequencingConfirmation) => {
                                                        format!(
                                                            "{} | status={} | reads={} | traces={} | targets={} | variants={}",
                                                            artifact_id,
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_read_count.unwrap_or(0),
                                                            row.analysis_trace_count.unwrap_or(0),
                                                            row.analysis_target_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0)
                                                        )
                                                    }
                                                    None => artifact_id.to_string(),
                                                }
                                            }
                                        }
                                        LineageNodeKind::Sequence if row.pool_size > 1 => {
                                            format!(
                                                "{} ({} bp) | pool={}",
                                                row.seq_id, row.length, row.pool_size
                                            )
                                        }
                                        LineageNodeKind::Sequence => {
                                            format!("{} ({} bp)", row.seq_id, row.length)
                                        }
                                    };
                                    let details_galley = painter.layout_no_wrap(
                                        detail_text,
                                        egui::FontId::proportional(details_font_size),
                                        egui::Color32::BLACK,
                                    );
                                    let details_anchor =
                                        pos + Vec2::new(lineage_name_offset(row) * graph_zoom, 10.0 * graph_zoom);
                                    let details_rect =
                                        egui::Rect::from_min_size(details_anchor, details_galley.size())
                                            .expand(3.0 * graph_zoom);
                                    if details_rect.contains(pointer) {
                                        return true;
                                    }
                                }
                                false
                            };
                            let hovered_node_id = pointer.and_then(|pointer| {
                                rows.iter()
                                    .filter_map(|row| {
                                        if !is_node_hit(row, pointer) {
                                            return None;
                                        }
                                        pos_by_node
                                            .get(&row.node_id)
                                            .map(|pos| (row.node_id.clone(), pointer.distance_sq(*pos)))
                                    })
                                    .min_by(|a, b| {
                                        a.1.partial_cmp(&b.1)
                                            .unwrap_or(std::cmp::Ordering::Equal)
                                    })
                                    .map(|(node_id, _)| node_id)
                            });
                            let mut used_label_rects = Vec::new();
                            for row in rows {
                                let pos = pos_by_node[&row.node_id];
                                let (anchor, name) = node_name(row, pos);
                                used_label_rects.push(egui::Rect::from_min_size(anchor, name.size()).expand(2.0));
                                used_label_rects.push(egui::Rect::from_center_size(
                                    pos, Vec2::new(2.0 * lineage_glyph_half_width(row), 36.0) * graph_zoom,
                                ));
                            }
                            if self.molecular_navigation.show {
                                self.molecular_navigation.project_hover = hovered_node_id.clone();
                            }
                            let mut op_label_galleys: HashMap<String, Arc<egui::Galley>> =
                                HashMap::new();
                            let mut retrieval_badge_rects: HashMap<String, egui::Rect> =
                                HashMap::new();
                            let edge_groups = Self::lineage_edge_groups(lineage_edges);
                            // Paint every connector before any text or clickable operation.
                            let op_node_size = (14.0 * graph_zoom).clamp(10.0, 20.0);
                            for (from, to, ids) in &edge_groups {
                                if let (Some(a), Some(b)) = (pos_by_node.get(from), pos_by_node.get(to)) {
                                    painter.line_segment([*a, *b], egui::Stroke::new(edge_stroke_width, egui::Color32::GRAY));
                                    if !Self::is_lineage_operation_hub_connector(ids) {
                                        used_label_rects.push(egui::Rect::from_center_size(
                                            a.lerp(*b, 0.5), Vec2::splat(op_node_size + 4.0),
                                        ));
                                    }
                                }
                            }
                            for (edge_idx, (from_node, to_node, op_ids)) in
                                edge_groups.iter().enumerate()
                            {
                                let Some(from) = pos_by_node.get(from_node) else {
                                    continue;
                                };
                                let Some(to) = pos_by_node.get(to_node) else {
                                    continue;
                                };
                                let mid = Pos2::new((from.x + to.x) * 0.5, (from.y + to.y) * 0.5);
                                let op_labels = Self::lineage_edge_operation_labels(op_ids, op_label_by_id);
                                let op_label = Self::lineage_edge_display_label(&op_labels);
                                let edge = *to - *from;
                                let edge_len = edge.length();
                                if edge_len < 0.1 {
                                    continue;
                                }
                                let edge_dir = edge / edge_len;
                                if Self::is_lineage_operation_hub_connector(op_ids) {
                                    continue;
                                }
                                let op_rect =
                                    egui::Rect::from_center_size(mid, Vec2::splat(op_node_size));
                                let is_reopenable_gibson_op = op_ids.len() == 1
                                    && self
                                        .lineage_reopenable_gibson_op_ids
                                        .contains(&op_ids[0]);
                                let is_reopenable_pcr_op = op_ids.len() == 1
                                    && self
                                        .lineage_reopenable_pcr_op_seq_ids
                                        .contains_key(&op_ids[0]);
                                let mut op_response = ui.interact(
                                    op_rect,
                                    ui.scope_id().with(("lineage_op", edge_idx)),
                                    egui::Sense::click(),
                                );
                                let op_accessible_name =
                                    Self::lineage_edge_accessible_name(&op_labels);
                                op_response = if is_reopenable_gibson_op {
                                    op_response.on_hover_text(format!(
                                        "{}\nClick to inspect the Gibson operation DAG.",
                                        op_accessible_name
                                    ))
                                } else if is_reopenable_pcr_op {
                                    op_response.on_hover_text(format!(
                                        "{}\nClick to open the PCR Designer for this PCR-related operation.",
                                        op_accessible_name
                                    ))
                                } else {
                                    op_response.on_hover_text(op_accessible_name)
                                };
                                if is_reopenable_gibson_op && op_response.clicked() {
                                    inspect_gibson_operation = Some(op_ids[0].clone());
                                } else if is_reopenable_pcr_op && op_response.clicked() {
                                    reopen_pcr_from_operation = Some(op_ids[0].clone());
                                }
                                let (op_symbol, op_fill_color) = Self::lineage_operation_glyph(&op_labels);
                                painter.rect_filled(op_rect, 2.0 * graph_zoom, op_fill_color);
                                painter.rect_stroke(
                                    op_rect,
                                    2.0 * graph_zoom,
                                        egui::Stroke::new(
                                        if (is_reopenable_gibson_op || is_reopenable_pcr_op)
                                            && op_response.hovered()
                                        {
                                            (1.8 * graph_zoom).clamp(1.2, 2.6)
                                        } else {
                                            (1.1 * graph_zoom).clamp(1.0, 2.0)
                                        },
                                        if (is_reopenable_gibson_op || is_reopenable_pcr_op)
                                            && op_response.hovered()
                                        {
                                            egui::Color32::from_rgb(250, 220, 80)
                                        } else {
                                            egui::Color32::from_rgb(55, 55, 55)
                                        },
                                    ),
                                    egui::StrokeKind::Inside,
                                );
                                let op_symbol_font_size = if op_symbol.len() > 1 {
                                    (8.4 * graph_zoom).clamp(7.0, 10.5)
                                } else {
                                    (9.4 * graph_zoom).clamp(7.8, 11.8)
                                };
                                painter.text(
                                    mid,
                                    egui::Align2::CENTER_CENTER,
                                    op_symbol,
                                    egui::FontId::monospace(op_symbol_font_size),
                                    egui::Color32::WHITE,
                                );
                                if edge_label_stride > 1 && edge_idx % edge_label_stride != 0 {
                                    continue;
                                }
                                let display = if simplify_labels {
                                    Self::compact_lineage_op_label(&op_label)
                                } else {
                                    Self::lineage_edge_accessible_name(&op_labels)
                                };
                                let galley = op_label_galleys
                                    .entry(display.clone())
                                    .or_insert_with(|| {
                                        painter.layout_no_wrap(
                                            display.clone(),
                                            egui::FontId::proportional(op_font_size),
                                            egui::Color32::BLACK,
                                        )
                                    })
                                    .clone();
                                let perp = Vec2::new(-edge_dir.y, edge_dir.x);
                                let mut placed = None;
                                for idx in 0..14 {
                                    let sign = if idx % 2 == 0 { 1.0 } else { -1.0 };
                                    let step = (idx / 2) as f32;
                                    let candidate_center =
                                        mid + perp * (12.0 + step * 12.0) * graph_zoom * sign;
                                    let candidate_rect = egui::Rect::from_center_size(
                                        candidate_center,
                                        Vec2::new(
                                            galley.size().x + 10.0 * graph_zoom,
                                            galley.size().y + 6.0 * graph_zoom,
                                        ),
                                    );
                                    if rect.contains_rect(candidate_rect) && !used_label_rects
                                        .iter()
                                        .any(|r| r.intersects(candidate_rect))
                                    {
                                        placed = Some((candidate_center, candidate_rect));
                                        break;
                                    }
                                }
                                let Some((label_center, bg_rect)) = placed else { continue };
                                used_label_rects.push(bg_rect);
                                painter.rect_filled(
                                    bg_rect,
                                    3.0 * graph_zoom,
                                    egui::Color32::from_gray(245),
                                );
                                painter.text(
                                    label_center,
                                    egui::Align2::CENTER_CENTER,
                                    display,
                                    egui::FontId::proportional(op_font_size),
                                    egui::Color32::BLACK,
                                );
                            }
                            for row in rows {
                                let Some(pos) = pos_by_node.get(&row.node_id).cloned() else {
                                    continue;
                                };
                                let is_selected = self
                                    .lineage_graph_selected_node_id
                                    .as_ref()
                                    .is_some_and(|node_id| node_id == &row.node_id);
                                let is_linked = self.molecular_navigation.show
                                    && self.molecular_navigation.linked_rows.contains(&row.node_id);
                                let is_hovered = hovered_node_id
                                    .as_ref()
                                    .is_some_and(|node_id| node_id == &row.node_id)
                                    || (self.molecular_navigation.show
                                        && self.molecular_navigation.hovered_rows.contains(&row.node_id));
                                let highlight_stroke = if is_selected {
                                    egui::Stroke::new(
                                        (2.4 * graph_zoom).clamp(1.6, 4.0),
                                        egui::Color32::from_rgb(250, 220, 80),
                                    )
                                } else if is_linked {
                                    egui::Stroke::new(
                                        (2.4 * graph_zoom).clamp(1.6, 4.0),
                                        super::molecular_navigation_ui::LINK_COLOR,
                                    )
                                } else if is_hovered {
                                    egui::Stroke::new(
                                        (2.0 * graph_zoom).clamp(1.4, 3.2),
                                        egui::Color32::from_rgb(230, 230, 150),
                                    )
                                } else {
                                    egui::Stroke::new(
                                        edge_stroke_width,
                                        egui::Color32::from_rgb(235, 196, 150),
                                    )
                                };
                                #[cfg(feature = "gui-test-support")]
                                if row.kind == LineageNodeKind::Sequence && row.pool_size <= 1 {
                                    let subject_scope =
                                        crate::gui_test_support::pseudonymous_subject_scope(&[
                                            &row.seq_id,
                                        ]);
                                    let interaction_rect = egui::Rect::from_center_size(
                                        pos,
                                        Vec2::splat(38.0 * graph_zoom),
                                    );
                                    let visible_rect = clipped_semantic_interaction_rect(
                                        interaction_rect,
                                        ui.clip_rect(),
                                    );
                                    crate::gui_test_support::register_rect(
                                        ui.ctx().clone(),
                                        crate::tutorial_gui_semantics::MAIN_PROJECT_SEQUENCE_OPEN,
                                        crate::tutorial_gui_semantics::WINDOW_MAIN,
                                        Some(&subject_scope),
                                        crate::gui_test_support::GuiTestWidgetKind::Button,
                                        visible_rect.unwrap_or(interaction_rect),
                                        visible_rect.is_some(),
                                        true,
                                        false,
                                        None,
                                    );
                                }
                                match row.kind {
                                    LineageNodeKind::Arrangement => {
                                        let rect = egui::Rect::from_center_size(
                                            pos,
                                            Vec2::new(56.0 * graph_zoom, 28.0 * graph_zoom),
                                        );
                                        painter.rect_filled(
                                            rect,
                                            5.0 * graph_zoom,
                                            if is_selected {
                                                egui::Color32::from_rgb(98, 140, 112)
                                            } else {
                                                egui::Color32::from_rgb(108, 154, 122)
                                            },
                                        );
                                        painter.rect_stroke(
                                            rect,
                                            5.0 * graph_zoom,
                                            highlight_stroke,
                                            egui::StrokeKind::Inside,
                                        );
                                    }
                                    LineageNodeKind::Macro => {
                                        let rect = egui::Rect::from_center_size(
                                            pos,
                                            Vec2::new(64.0 * graph_zoom, 30.0 * graph_zoom),
                                        );
                                        painter.rect_filled(
                                            rect,
                                            4.0 * graph_zoom,
                                            if is_selected {
                                                egui::Color32::from_rgb(118, 118, 128)
                                            } else {
                                                egui::Color32::from_rgb(98, 98, 108)
                                            },
                                        );
                                        painter.rect_stroke(
                                            rect,
                                            4.0 * graph_zoom,
                                            highlight_stroke,
                                            egui::StrokeKind::Inside,
                                        );
                                    }
                                    LineageNodeKind::Analysis => {
                                        let rect = egui::Rect::from_center_size(
                                            pos,
                                            if Self::is_lineage_operation_hub(row) {
                                                Vec2::new(74.0 * graph_zoom, 30.0 * graph_zoom)
                                            } else {
                                                Vec2::new(62.0 * graph_zoom, 28.0 * graph_zoom)
                                            },
                                        );
                                        painter.rect_filled(
                                            rect,
                                            4.0 * graph_zoom,
                                            if Self::is_lineage_operation_hub(row) {
                                                if is_selected {
                                                    egui::Color32::from_rgb(76, 162, 142)
                                                } else {
                                                    egui::Color32::from_rgb(62, 142, 124)
                                                }
                                            } else if is_selected {
                                                egui::Color32::from_rgb(156, 112, 184)
                                            } else {
                                                egui::Color32::from_rgb(140, 98, 172)
                                            },
                                        );
                                        painter.rect_stroke(
                                            rect,
                                            4.0 * graph_zoom,
                                            highlight_stroke,
                                            egui::StrokeKind::Inside,
                                        );
                                    }
                                    LineageNodeKind::Sequence if row.pool_size > 1 => {
                                        let points = vec![
                                            pos + Vec2::new(0.0, -16.0 * graph_zoom),
                                            pos + Vec2::new(16.0 * graph_zoom, 0.0),
                                            pos + Vec2::new(0.0, 16.0 * graph_zoom),
                                            pos + Vec2::new(-16.0 * graph_zoom, 0.0),
                                        ];
                                        painter.add(egui::Shape::convex_polygon(
                                            points,
                                            if is_selected {
                                                egui::Color32::from_rgb(205, 140, 80)
                                            } else {
                                                egui::Color32::from_rgb(180, 120, 70)
                                            },
                                            highlight_stroke,
                                        ));
                                    }
                                    LineageNodeKind::Sequence => {
                                        painter.circle_filled(
                                            pos,
                                            node_radius,
                                            if is_selected {
                                                egui::Color32::from_rgb(70, 125, 215)
                                            } else {
                                                egui::Color32::from_rgb(90, 140, 210)
                                            },
                                        );
                                        painter.circle_stroke(pos, node_radius, highlight_stroke);
                                    }
                                }
                                let node_id_label = match row.kind {
                                    LineageNodeKind::Arrangement => row
                                        .arrangement_id
                                        .as_ref()
                                        .map(|id| Self::compact_lineage_node_label(id, 12))
                                        .unwrap_or_else(|| {
                                            Self::compact_lineage_node_label(&row.node_id, 12)
                                        }),
                                    LineageNodeKind::Macro => row
                                        .macro_instance_id
                                        .as_ref()
                                        .map(|id| Self::compact_lineage_node_label(id, 12))
                                        .unwrap_or_else(|| {
                                            Self::compact_lineage_node_label(&row.node_id, 12)
                                        }),
                                    LineageNodeKind::Analysis => row
                                        .analysis_artifact_id
                                        .as_ref()
                                        .map(|id| Self::compact_lineage_node_label(id, 12))
                                        .unwrap_or_else(|| {
                                            if Self::is_lineage_operation_hub(row) {
                                                "GB".to_string()
                                            } else {
                                                Self::compact_lineage_node_label(&row.node_id, 12)
                                            }
                                        }),
                                    LineageNodeKind::Sequence => {
                                        Self::compact_lineage_node_label(&row.node_id, 10)
                                    }
                                };
                                let node_id_galley = lineage_single_line(
                                    &painter,
                                    node_id_label,
                                    egui::FontId::monospace(node_id_font_size),
                                    egui::Color32::WHITE,
                                    (lineage_glyph_half_width(row) - 2.0) * 2.0 * graph_zoom,
                                );
                                painter.galley(pos - node_id_galley.size() * 0.5, node_id_galley, egui::Color32::WHITE);
                                if let Some(descriptor) = &row.retrieval_descriptor {
                                    let badge_center = pos + Vec2::new(16.0 * graph_zoom, -18.0 * graph_zoom);
                                    let badge_rect = egui::Rect::from_center_size(
                                        badge_center,
                                        Vec2::new(
                                            (28.0 * graph_zoom).clamp(18.0, 36.0),
                                            (14.0 * graph_zoom).clamp(10.0, 20.0),
                                        ),
                                    );
                                    painter.rect_filled(
                                        badge_rect,
                                        3.0 * graph_zoom,
                                        egui::Color32::from_rgb(188, 146, 48),
                                    );
                                    painter.rect_stroke(
                                        badge_rect,
                                        3.0 * graph_zoom,
                                        egui::Stroke::new(
                                            (1.0 * graph_zoom).clamp(0.8, 1.8),
                                            egui::Color32::from_rgb(80, 62, 20),
                                        ),
                                        egui::StrokeKind::Inside,
                                    );
                                    painter.text(
                                        badge_rect.center(),
                                        egui::Align2::CENTER_CENTER,
                                        Self::lineage_retrieval_pattern_label(descriptor),
                                        egui::FontId::monospace((8.0 * graph_zoom).clamp(6.8, 10.5)),
                                        egui::Color32::BLACK,
                                    );
                                    retrieval_badge_rects.insert(row.node_id.clone(), badge_rect);
                                }
                                if let Some(badge) = collapsed_group_badges.get(&row.node_id) {
                                    let chip_font =
                                        egui::FontId::monospace((8.2 * graph_zoom).clamp(6.8, 10.8));
                                    let chip_spacing = 3.0 * graph_zoom;
                                    let mut chips: Vec<(String, egui::Color32)> =
                                        Vec::with_capacity(5);
                                    chips.push((
                                        badge.total_ops.min(99).to_string(),
                                        egui::Color32::from_rgb(52, 52, 52),
                                    ));
                                    for (family, count) in badge.families.iter().take(3) {
                                        let symbol = Self::lineage_operation_symbol_for_family(family);
                                        let label = if *count > 1 {
                                            format!("{}{}", symbol, (*count).min(99))
                                        } else {
                                            symbol.to_string()
                                        };
                                        chips.push((label, Self::lineage_operation_color_for_family(family)));
                                    }
                                    if badge.families.len() > 3 {
                                        chips.push((
                                            format!("+{}", badge.families.len() - 3),
                                            egui::Color32::from_rgb(95, 95, 95),
                                        ));
                                    }

                                    let mut chip_sizes: Vec<Vec2> = Vec::with_capacity(chips.len());
                                    let mut total_width = 0.0f32;
                                    for (label, _) in &chips {
                                        let galley = painter.layout_no_wrap(
                                            label.clone(),
                                            chip_font.clone(),
                                            egui::Color32::WHITE,
                                        );
                                        let size = Vec2::new(
                                            (galley.size().x + 8.0 * graph_zoom)
                                                .max(12.0 * graph_zoom),
                                            (galley.size().y + 4.0 * graph_zoom)
                                                .max(10.0 * graph_zoom),
                                        );
                                        total_width += size.x;
                                        chip_sizes.push(size);
                                    }
                                    total_width += chip_spacing * chips.len().saturating_sub(1) as f32;
                                    let mut chip_x = pos.x - total_width * 0.5;
                                    let chip_y = pos.y - 24.0 * graph_zoom;
                                    for ((label, fill), size) in chips.into_iter().zip(chip_sizes) {
                                        let chip_rect = egui::Rect::from_min_size(
                                            Pos2::new(chip_x, chip_y),
                                            size,
                                        );
                                        painter.rect_filled(chip_rect, 2.8 * graph_zoom, fill);
                                        painter.rect_stroke(
                                            chip_rect,
                                            2.8 * graph_zoom,
                                            egui::Stroke::new(
                                                (0.9 * graph_zoom).clamp(0.7, 1.6),
                                                egui::Color32::from_rgb(40, 40, 40),
                                            ),
                                            egui::StrokeKind::Inside,
                                        );
                                        painter.text(
                                            chip_rect.center(),
                                            egui::Align2::CENTER_CENTER,
                                            label,
                                            chip_font.clone(),
                                            egui::Color32::WHITE,
                                        );
                                        chip_x += size.x + chip_spacing;
                                    }
                                }
                                let (anchor, galley) = node_name(row, pos);
                                painter.rect_filled(
                                    egui::Rect::from_min_size(anchor, galley.size()).expand(1.0),
                                    1.0, ui.visuals().panel_fill,
                                );
                                painter.galley(anchor, galley, name_color);
                                if !simplify_labels {
                                    let detail_text = match row.kind {
                                        LineageNodeKind::Arrangement => {
                                            let ladders = if row.ladders.is_empty() {
                                                "auto".to_string()
                                            } else {
                                                row.ladders.join(" + ")
                                            };
                                            format!(
                                                "{} lane(s) | mode={} | ladders={}",
                                                row.lane_container_ids.len(),
                                                row.arrangement_mode
                                                    .as_deref()
                                                    .unwrap_or("Serial")
                                                    .to_lowercase(),
                                                ladders
                                            )
                                        }
                                        LineageNodeKind::Macro => format!(
                                            "ops={} | template={} | status={}",
                                            row.macro_op_ids.len(),
                                            row.macro_template_name
                                                .as_deref()
                                                .unwrap_or("-"),
                                            row.macro_status.as_deref().unwrap_or("ok")
                                        ),
                                        LineageNodeKind::Analysis => {
                                            if Self::is_lineage_operation_hub(row) {
                                                format!("op={}", row.created_by_op)
                                            } else {
                                                let artifact_id = row
                                                    .analysis_artifact_id
                                                    .as_deref()
                                                    .unwrap_or(&row.display_name);
                                                let mode = row.analysis_mode.as_deref().unwrap_or("-");
                                                match row.analysis_kind {
                                                    Some(LineageAnalysisKind::Dotplot) => format!(
                                                        "dotplot={} | mode={} | provenance={} | points={}",
                                                        artifact_id,
                                                        mode,
                                                        row.analysis_status
                                                            .as_deref()
                                                            .unwrap_or("manual (no reasoning citation)"),
                                                        row.analysis_point_count.unwrap_or(0)
                                                    ),
                                                    Some(LineageAnalysisKind::FlexibilityTrack) => {
                                                        format!(
                                                            "track={} | model={} | bins={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_bin_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::RnaReadInterpretation) => {
                                                        format!(
                                                            "rna_report={} | profile={} | status={} | reads={} | seed_passed={} | aligned={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_read_count.unwrap_or(0),
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::PrimerDesign) => {
                                                        format!(
                                                            "primer_report={} | backend={} | pairs={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_target_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::PrimerSpecificity) => {
                                                        format!(
                                                            "primer_specificity={} | target={} | status={} | products={} | failing_off_targets={}",
                                                            artifact_id,
                                                            row.analysis_reference_seq_id
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::QpcrDesign) => {
                                                        format!(
                                                            "qpcr_report={} | backend={} | assays={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_target_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::RestrictionCloningPcrHandoff) => {
                                                        format!(
                                                            "restriction_handoff={} | mode={} | status={} | vector={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_reference_seq_id
                                                                .as_deref()
                                                                .unwrap_or("-")
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::ProteinDerivation) => {
                                                        format!(
                                                            "protein_derivation={} | mode={} | proteins={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_target_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::ReverseTranslation) => {
                                                        format!(
                                                            "reverse_translation={} | profile={} | table={} | coding_bp={} | protein_aa={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_target_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::ConstructReasoning) => {
                                                        format!(
                                                            "construct_reasoning={} | objective={} | evidence={} | decisions={} | candidates={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0),
                                                            row.analysis_target_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::ProteinEvidence) => {
                                                        format!("protein evidence={} | {} aa", artifact_id, row.length)
                                                    }
                                                    Some(LineageAnalysisKind::UniprotProjection) => {
                                                        format!(
                                                            "uniprot_projection={} | entry={} | transcripts={}",
                                                            artifact_id,
                                                            mode,
                                                            row.analysis_target_count.unwrap_or(0)
                                                        )
                                                    }
                                                    Some(LineageAnalysisKind::SequencingConfirmation) => {
                                                        format!(
                                                            "confirmation={} | status={} | reads={} | traces={} | targets={} | variants={}",
                                                            artifact_id,
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_read_count.unwrap_or(0),
                                                            row.analysis_trace_count.unwrap_or(0),
                                                            row.analysis_target_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0)
                                                        )
                                                    }
                                                    None => format!("analysis={artifact_id}"),
                                                }
                                            }
                                        }
                                        LineageNodeKind::Sequence if row.pool_size > 1 => {
                                            format!(
                                                "{} ({} bp) | pool={}",
                                                row.seq_id, row.length, row.pool_size
                                            )
                                        }
                                        LineageNodeKind::Sequence => {
                                            format!("{} ({} bp)", row.seq_id, row.length)
                                        }
                                    };
                                    painter.text(
                                        pos + Vec2::new(lineage_name_offset(row) * graph_zoom, 10.0 * graph_zoom),
                                        egui::Align2::LEFT_TOP,
                                        detail_text,
                                        egui::FontId::proportional(details_font_size),
                                        ui.visuals().text_color(),
                                    );
                                }
                            }

                            let hit_row = hovered_node_id
                                .as_ref()
                                .and_then(|node_id| rows.iter().find(|row| &row.node_id == node_id));
                            let hovered_retrieval_node_id = pointer.and_then(|pointer| {
                                retrieval_badge_rects
                                    .iter()
                                    .find_map(|(node_id, rect)| rect.contains(pointer).then_some(node_id.clone()))
                            });
                            let hovered_retrieval_row = hovered_retrieval_node_id
                                .as_ref()
                                .and_then(|node_id| rows.iter().find(|row| &row.node_id == node_id));
                            let hover_row = hit_row.or(hovered_retrieval_row);
                            if let Some(row) = hover_row {
                                let mut hover_pool_range: Option<(usize, usize)> = None;
                                let mut hover_ladder_hint: Option<String> = None;
                                if row.kind == LineageNodeKind::Sequence && row.pool_size > 1 {
                                    let member_lengths: Vec<crate::pool_gel::GelSampleMember> = {
                                        let engine = self.engine.read().unwrap();
                                        row.pool_members
                                            .iter()
                                            .filter_map(|seq_id| {
                                                engine
                                                    .state()
                                                    .sequences
                                                    .get(seq_id)
                                                    .map(|dna| crate::pool_gel::GelSampleMember {
                                                        seq_id: seq_id.clone(),
                                                        bp: dna.len(),
                                                        topology_form: crate::engine::GentleEngine::infer_gel_topology_form_from_dna(dna),
                                                    })
                                            })
                                            .collect()
                                    };
                                    if !member_lengths.is_empty() {
                                        let min_bp = member_lengths
                                            .iter()
                                            .map(|member| member.bp)
                                            .min()
                                            .unwrap_or(0);
                                        let max_bp = member_lengths
                                            .iter()
                                            .map(|member| member.bp)
                                            .max()
                                            .unwrap_or(min_bp);
                                        hover_pool_range = Some((min_bp, max_bp));
                                        if let Ok(layout) =
                                            crate::pool_gel::build_pool_gel_layout(
                                                &member_lengths,
                                                &[],
                                                None,
                                            )
                                            && !layout.selected_ladders.is_empty() {
                                                hover_ladder_hint = Some(layout.selected_ladders.join(" + "));
                                            }
                                    }
                                }
                                let tooltip_member_preview = if row.kind == LineageNodeKind::Sequence
                                    && row.pool_size > 1
                                {
                                    row.pool_members
                                        .iter()
                                        .take(6)
                                        .cloned()
                                        .collect::<Vec<_>>()
                                        .join(", ")
                                } else {
                                    String::new()
                                };
                                resp.clone().on_hover_ui_at_pointer(|ui| {
                                    ui.strong(&row.display_name);
                                    match row.kind {
                                        LineageNodeKind::Arrangement => {
                                            let ladders = if row.ladders.is_empty() {
                                                "auto".to_string()
                                            } else {
                                                row.ladders.join(" + ")
                                            };
                                            ui.monospace(format!(
                                                "{} | mode={} | lanes={} | ladders={}",
                                                row.arrangement_id
                                                    .as_deref()
                                                    .unwrap_or(&row.seq_id),
                                                row.arrangement_mode
                                                    .as_deref()
                                                    .unwrap_or("Serial")
                                                    .to_lowercase(),
                                                row.lane_container_ids.len(),
                                                ladders
                                            ));
                                        }
                                        LineageNodeKind::Macro => {
                                            ui.monospace(format!(
                                                "{} | template={} | status={} | ops={}",
                                                row.macro_instance_id
                                                    .as_deref()
                                                    .unwrap_or(&row.seq_id),
                                                row.macro_template_name
                                                    .as_deref()
                                                    .unwrap_or("-"),
                                                row.macro_status.as_deref().unwrap_or("ok"),
                                                row.macro_op_ids.len()
                                            ));
                                            if let Some(routine_id) = &row.macro_routine_id {
                                                ui.small(format!("routine_id={routine_id}"));
                                            }
                                            if let Some(status_message) = &row.macro_status_message {
                                                ui.small(format!("status_message={status_message}"));
                                            }
                                        }
                                        LineageNodeKind::Analysis => {
                                            if Self::is_lineage_operation_hub(row) {
                                                ui.monospace(format!(
                                                    "{} | op={}",
                                                    row.display_name, row.created_by_op
                                                ));
                                                ui.small(
                                                    "Click to reopen the Gibson specialist for this cloning operation.",
                                                );
                                            } else {
                                                let artifact_id = row
                                                    .analysis_artifact_id
                                                    .as_deref()
                                                    .unwrap_or(&row.display_name);
                                                let mode = row.analysis_mode.as_deref().unwrap_or("-");
                                                let analysis_kind = row
                                                    .analysis_kind
                                                    .map(LineageAnalysisKind::as_str)
                                                    .unwrap_or("analysis");
                                                ui.monospace(format!(
                                                    "{} | kind={} | mode={}",
                                                    artifact_id, analysis_kind, mode
                                                ));
                                                match row.analysis_kind {
                                                    Some(LineageAnalysisKind::Dotplot) => {
                                                        ui.small(format!(
                                                            "query={} | reference={} | provenance={} | points={}",
                                                            row.seq_id,
                                                            row.analysis_reference_seq_id
                                                                .as_deref()
                                                                .unwrap_or(&row.seq_id),
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("manual (no reasoning citation)"),
                                                            row.analysis_point_count.unwrap_or(0)
                                                        ));
                                                    }
                                                    Some(LineageAnalysisKind::FlexibilityTrack) => {
                                                        ui.small(format!(
                                                            "seq={} | bins={}",
                                                            row.seq_id,
                                                            row.analysis_bin_count.unwrap_or(0)
                                                        ));
                                                    }
                                                    Some(LineageAnalysisKind::RnaReadInterpretation) => {
                                                        ui.small(format!(
                                                            "seq={} | profile={} | status={} | reads={} | seed_passed={} | aligned={} | target_genes={}",
                                                            row.seq_id,
                                                            row.analysis_mode
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_read_count.unwrap_or(0),
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0),
                                                            row.analysis_target_count.unwrap_or(0)
                                                        ));
                                                    }
                                                    Some(LineageAnalysisKind::PrimerDesign) => {
                                                        ui.small(format!(
                                                            "template={} | backend={} | pairs={}",
                                                            row.seq_id,
                                                            row.analysis_mode
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_target_count.unwrap_or(0)
                                                        ));
                                                    }
                                                    Some(LineageAnalysisKind::PrimerSpecificity) => {
                                                        ui.small(format!(
                                                            "template={} | target={} | database_kind={} | status={} | products={} | failing_off_targets={}",
                                                            row.seq_id,
                                                            row.analysis_reference_seq_id
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_mode
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0)
                                                        ));
                                                    }
                                                    Some(LineageAnalysisKind::QpcrDesign) => {
                                                        ui.small(format!(
                                                            "template={} | backend={} | assays={}",
                                                            row.seq_id,
                                                            row.analysis_mode
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_target_count.unwrap_or(0)
                                                        ));
                                                    }
                                                    Some(LineageAnalysisKind::RestrictionCloningPcrHandoff) => {
                                                        ui.small(format!(
                                                            "template={} | vector={} | mode={} | status={}",
                                                            row.seq_id,
                                                            row.analysis_reference_seq_id
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_mode
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-")
                                                        ));
                                                    }
                                                    Some(LineageAnalysisKind::ProteinDerivation) => {
                                                        ui.small(format!(
                                                            "source={} | mode={} | proteins={}",
                                                            row.seq_id,
                                                            row.analysis_mode
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_target_count.unwrap_or(0)
                                                        ));
                                                    }
                                                    Some(LineageAnalysisKind::ReverseTranslation) => {
                                                        ui.small(format!(
                                                            "protein={} | product={} | profile={} | table={} | coding_bp={} | protein_aa={}",
                                                            row.seq_id,
                                                            row.analysis_reference_seq_id
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_mode
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_target_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0)
                                                        ));
                                                    }
                                                    Some(LineageAnalysisKind::ConstructReasoning) => {
                                                        ui.small(format!(
                                                            "seq={} | objective={} | goal={} | evidence={} | decisions={} | candidates={}",
                                                            row.seq_id,
                                                            row.analysis_mode
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_point_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0),
                                                            row.analysis_target_count.unwrap_or(0)
                                                        ));
                                                    }
                                                    Some(LineageAnalysisKind::ProteinEvidence) => {
                                                        ui.small("Stored protein evidence. Open it to review linked reference candidates.");
                                                    }
                                                    Some(LineageAnalysisKind::UniprotProjection) => {
                                                        ui.small(format!(
                                                            "seq={} | entry={} | transcript_filter={} | transcripts={}",
                                                            row.seq_id,
                                                            row.analysis_mode
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("all_transcripts"),
                                                            row.analysis_target_count.unwrap_or(0)
                                                        ));
                                                    }
                                                    Some(LineageAnalysisKind::SequencingConfirmation) => {
                                                        ui.small(format!(
                                                            "expected={} | baseline={} | status={} | reads={} | traces={} | targets={} | variants={}",
                                                            row.seq_id,
                                                            row.analysis_reference_seq_id
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_status
                                                                .as_deref()
                                                                .unwrap_or("-"),
                                                            row.analysis_read_count.unwrap_or(0),
                                                            row.analysis_trace_count.unwrap_or(0),
                                                            row.analysis_target_count.unwrap_or(0),
                                                            row.analysis_variant_count.unwrap_or(0)
                                                        ));
                                                    }
                                                    None => {}
                                                }
                                            }
                                        }
                                        LineageNodeKind::Sequence => {
                                            ui.monospace(format!(
                                                "{} | {} bp | {}",
                                                row.seq_id,
                                                row.length,
                                                if row.circular { "circular" } else { "linear" }
                                            ));
                                        }
                                    }
                                    ui.small(format!("node={} | origin={}", row.node_id, row.origin));
                                    ui.small(format!("parents={} | op={}", row.parents.len(), row.created_by_op));
                                    if let Some(badge) = collapsed_group_badges.get(&row.node_id) {
                                        ui.separator();
                                        ui.small(format!(
                                            "collapsed hidden operations={}",
                                            badge.total_ops
                                        ));
                                        ui.small(format!(
                                            "hidden families={}",
                                            Self::lineage_hidden_op_families_summary(badge, 5)
                                        ));
                                    }
                                    if let Some(anchor) = &row.genome_anchor_summary {
                                        let strand = anchor.strand.unwrap_or('+');
                                        let mut anchor_text = format!(
                                            "anchor={} {}:{}-{} (strand {})",
                                            anchor.genome_id,
                                            anchor.chromosome,
                                            anchor.start_1based,
                                            anchor.end_1based,
                                            strand
                                        );
                                        if row.is_full_genome_sequence {
                                            anchor_text
                                                .push_str(" | full chromosome/genome sequence");
                                        }
                                        ui.small(anchor_text);
                                    }
                                    if let Some(descriptor) = row.retrieval_descriptor.as_ref() {
                                        ui.separator();
                                        ui.small(Self::lineage_retrieval_pattern_tooltip(
                                            descriptor,
                                            row.genome_anchor_summary.as_ref(),
                                        ));
                                    }
                                    match row.kind {
                                        LineageNodeKind::Arrangement => {
                                            if !row.lane_container_ids.is_empty() {
                                                ui.separator();
                                                let preview = row
                                                    .lane_container_ids
                                                    .iter()
                                                    .take(6)
                                                    .cloned()
                                                    .collect::<Vec<_>>()
                                                    .join(", ");
                                                ui.small(format!("lane containers: {preview}"));
                                                if row.lane_container_ids.len() > 6 {
                                                    ui.small(format!(
                                                        "... and {} more",
                                                        row.lane_container_ids.len() - 6
                                                    ));
                                                }
                                            }
                                        }
                                        LineageNodeKind::Macro => {
                                            if !row.macro_inputs.is_empty() || !row.macro_outputs.is_empty() {
                                                ui.separator();
                                                if !row.macro_inputs.is_empty() {
                                                    let preview = row
                                                        .macro_inputs
                                                        .iter()
                                                        .map(|binding| {
                                                            format!(
                                                                "{}={}",
                                                                binding.port_id,
                                                                binding.values.join(",")
                                                            )
                                                        })
                                                        .take(4)
                                                        .collect::<Vec<_>>()
                                                        .join(" | ");
                                                    if !preview.is_empty() {
                                                        ui.small(format!("inputs: {preview}"));
                                                    }
                                                }
                                                if !row.macro_outputs.is_empty() {
                                                    let preview = row
                                                        .macro_outputs
                                                        .iter()
                                                        .map(|binding| {
                                                            format!(
                                                                "{}={}",
                                                                binding.port_id,
                                                                binding.values.join(",")
                                                            )
                                                        })
                                                        .take(4)
                                                        .collect::<Vec<_>>()
                                                        .join(" | ");
                                                    if !preview.is_empty() {
                                                        ui.small(format!("outputs: {preview}"));
                                                    }
                                                }
                                            }
                                            if !row.macro_op_ids.is_empty() {
                                                let preview = row
                                                    .macro_op_ids
                                                    .iter()
                                                    .take(6)
                                                    .cloned()
                                                    .collect::<Vec<_>>()
                                                    .join(", ");
                                                ui.small(format!("op_ids: {preview}"));
                                            }
                                        }
                                        LineageNodeKind::Analysis => {
                                            if let Some(artifact_id) =
                                                row.analysis_artifact_id.as_deref()
                                            {
                                                ui.separator();
                                                ui.small(format!("artifact_id={artifact_id}"));
                                            }
                                            if let Some(reference_seq_id) =
                                                row.analysis_reference_seq_id.as_deref()
                                            {
                                                ui.small(format!("reference_seq_id={reference_seq_id}"));
                                            }
                                        }
                                        LineageNodeKind::Sequence if row.pool_size > 1 => {
                                            ui.separator();
                                            ui.small(format!("pool members={}", row.pool_size));
                                            if let Some((min_bp, max_bp)) = hover_pool_range {
                                                ui.small(format!(
                                                    "pool range={}..{} bp",
                                                    min_bp, max_bp
                                                ));
                                            }
                                            if let Some(ladders) = &hover_ladder_hint {
                                                ui.small(format!("suggested ladders={}", ladders));
                                            }
                                            if !tooltip_member_preview.is_empty() {
                                                ui.small(format!(
                                                    "members: {}",
                                                    tooltip_member_preview
                                                ));
                                            }
                                        }
                                        LineageNodeKind::Sequence => {}
                                    }
                                });
                            }
                            let context_row = self.lineage_context_row(&resp, &rows, hover_row);
                            let context_node_id = context_row.as_ref().map(|row| row.node_id.clone());
                            resp.clone().context_menu(|ui| {
                                if let Some(node_id) = context_node_id.as_ref() {
                                    self.render_lineage_group_context_menu(
                                        ui,
                                        node_id,
                                        context_row.as_ref(),
                                        &leaf_node_ids,
                                        &valid_lineage_node_ids,
                                        &mut persist_workspace_after_frame,
                                    );
                                } else {
                                    ui.label("Graph workspace");
                                    if ui.button(self.tr("lineage.view.table")).clicked() {
                                        self.lineage_graph_view = false;
                                        persist_workspace_after_frame = true;
                                        ui.close();
                                    }
                                    ui.add(egui::Label::new("Right-click a sequence or report to inspect it and see useful next steps. Add sequences with File > Open sequence; if an item changed, reopen its menu.").wrap());
                                }
                                ui.separator();
                                if ui
                                    .button("Save Graph as SVG...")
                                    .on_hover_text(
                                        "Export the currently visible lineage graph view as SVG",
                                    )
                                    .clicked()
                                {
                                    request_export_lineage_svg = true;
                                    ui.close();
                                }
                            });
                            let (space_pan_requested, option_pan_requested, modifiers) = ui
                                .input(|i| {
                                    (
                                        i.key_down(Key::Space),
                                        scroll_input_policy::option_pan_modifier_active(i.modifiers),
                                        i.modifiers,
                                    )
                                });
                            if resp.drag_started() {
                                if option_pan_requested || (space_pan_requested && hover_row.is_none())
                                {
                                    self.lineage_graph_pan_origin = Some(graph_scroll_offset);
                                    self.lineage_graph_drag_origin = None;
                                } else if let Some(row) = hover_row {
                                    let start_offset = self
                                        .lineage_graph_node_offsets
                                        .get(&row.node_id)
                                        .copied()
                                        .unwrap_or(Vec2::ZERO);
                                    self.lineage_graph_drag_origin =
                                        Some((row.node_id.clone(), start_offset));
                                    self.lineage_graph_pan_origin = None;
                                    self.lineage_graph_selected_node_id = Some(row.node_id.clone());
                                } else {
                                    self.lineage_graph_drag_origin = None;
                                    self.lineage_graph_pan_origin = None;
                                }
                            }
                            if let Some(start_scroll_offset) = self.lineage_graph_pan_origin {
                                if resp.dragged() {
                                    let next_offset = start_scroll_offset - resp.drag_delta();
                                    graph_scroll_offset = Vec2::new(
                                        next_offset.x.max(0.0),
                                        next_offset.y.max(0.0),
                                    );
                                }
                                if resp.drag_stopped() {
                                    self.lineage_graph_pan_origin = None;
                                }
                            }
                            if self.lineage_graph_pan_origin.is_none()
                                && let Some((node_id, start_offset)) =
                                    self.lineage_graph_drag_origin.clone()
                                {
                                    if resp.dragged() {
                                        self.lineage_graph_node_offsets
                                            .insert(node_id.clone(), start_offset + resp.drag_delta());
                                    }
                                    if resp.drag_stopped() {
                                        self.lineage_graph_drag_origin = None;
                                        persist_workspace_after_frame = true;
                                    }
                                }
                            if let Some(cursor) = scroll_input_policy::canvas_hover_cursor(
                                modifiers,
                                true,
                                self.lineage_graph_pan_origin.is_some(),
                                self.lineage_graph_drag_origin.is_some(),
                                graph_wheel_intent,
                            ) {
                                ui.output_mut(|o| o.cursor_icon = cursor);
                            } else if space_pan_requested && hover_row.is_none() {
                                ui.output_mut(|o| o.cursor_icon = egui::CursorIcon::Grab);
                            }
                            if self.lineage_graph_pan_origin.is_none()
                                && self.lineage_graph_drag_origin.is_none()
                            {
                                let mut retrieval_click_consumed = false;
                                if resp.clicked()
                                    && let Some(row) = hovered_retrieval_row
                                        && let Some(descriptor) = row.retrieval_descriptor.clone() {
                                            self.lineage_graph_selected_node_id =
                                                Some(row.node_id.clone());
                                            open_lineage_retrieval = Some(descriptor);
                                            retrieval_click_consumed = true;
                                        }
                                if !retrieval_click_consumed {
                                    if resp.clicked() {
                                        self.lineage_graph_selected_node_id =
                                            hover_row.map(|row| row.node_id.clone());
                                        if self.molecular_navigation.show {
                                            workflow_click = hover_row.cloned();
                                        }
                                        if let Some(row) = hover_row
                                            && Self::is_lineage_operation_hub(row)
                                                && self
                                                    .lineage_reopenable_gibson_op_ids
                                                    .contains(&row.created_by_op)
                                            {
                                                inspect_gibson_operation =
                                                    Some(row.created_by_op.clone());
                                            }
                                    }
                                    if let Some(row) = hover_row
                                        && resp.double_clicked() {
                                            match row.kind {
                                                LineageNodeKind::Arrangement => {}
                                                LineageNodeKind::Macro => {}
                                                LineageNodeKind::Analysis => {
                                                    if Self::is_lineage_operation_hub(row) {
                                                        reopen_gibson_from_operation =
                                                            Some(row.created_by_op.clone());
                                                    } else {
                                                        if let Some((kind, seq_id, artifact_id)) =
                                                            Self::lineage_analysis_open_payload(row)
                                                        {
                                                            open_lineage_analysis =
                                                                Some((kind, seq_id, artifact_id));
                                                        } else {
                                                            open_seq = Some(row.seq_id.clone());
                                                        }
                                                    }
                                                }
                                                LineageNodeKind::Sequence if row.pool_size > 1 => {
                                                    open_pool = Some((
                                                        row.seq_id.clone(),
                                                        row.pool_members.clone(),
                                                    ));
                                                }
                                                LineageNodeKind::Sequence => {
                                                    open_seq = Some(row.seq_id.clone());
                                                }
                                            }
                                        }
                                }
                            }
                            if self.lineage_graph_drag_origin.is_some()
                                && !ui.input(|i| i.pointer.primary_down())
                            {
                                self.lineage_graph_drag_origin = None;
                                persist_workspace_after_frame = true;
                            }
                            if self.lineage_graph_pan_origin.is_some()
                                && !ui.input(|i| i.pointer.primary_down())
                            {
                                self.lineage_graph_pan_origin = None;
                            }
                        });
                    let max_scroll_x =
                        (graph_scroll_output.content_size.x - graph_scroll_output.inner_rect.width())
                            .max(0.0);
                    let max_scroll_y = (graph_scroll_output.content_size.y
                        - graph_scroll_output.inner_rect.height())
                    .max(0.0);
                    if self.lineage_graph_pan_origin.is_some() {
                        graph_scroll_offset.x = graph_scroll_offset.x.clamp(0.0, max_scroll_x);
                        graph_scroll_offset.y = graph_scroll_offset.y.clamp(0.0, max_scroll_y);
                    } else {
                        let mut measured_offset = graph_scroll_output.state.clamped_offset();
                        measured_offset.x = measured_offset.x.clamp(0.0, max_scroll_x);
                        measured_offset.y = measured_offset.y.clamp(0.0, max_scroll_y);
                        graph_scroll_offset = measured_offset;
                    }
                    });
                },
            );
        } else {
            let table_panel_width = ui.available_width().max(1.0);
            let table_panel_height = graph_area_height.max(LINEAGE_MAIN_TOP_PANEL_MIN_HEIGHT);
            let mut toggle_group_collapse_id: Option<String> = None;
            ui.allocate_ui_with_layout(
                egui::vec2(table_panel_width, table_panel_height),
                egui::Layout::top_down(egui::Align::Min),
                |ui| {
                    ui.set_min_width(table_panel_width);
                    ui.set_max_width(table_panel_width);
                    egui::ScrollArea::both()
                        .id_salt("lineage_table_scroll")
                        .auto_shrink([false, false])
                        .max_height(ui.available_height())
                        .show(ui, |ui| {
                    scroll_input_policy::apply_scrollarea_keyboard_navigation(
                        ui,
                        scroll_input_policy::DEFAULT_SCROLLAREA_KEYBOARD_STEP,
                    );
                    egui::Grid::new("lineage_table_grid")
                        .striped(true)
                        .min_col_width(72.0)
                        .spacing(egui::vec2(10.0, 6.0))
                        .show(ui, |ui| {
                            ui.strong(self.tr("lineage.table.node"));
                            ui.strong(self.tr("lineage.table.sequence"));
                            ui.strong(self.tr("lineage.table.parents"));
                            ui.strong(self.tr("lineage.table.origin"));
                            ui.strong(self.tr("lineage.table.op"));
                            ui.strong(self.tr("lineage.table.length"));
                            ui.strong(self.tr("lineage.table.topology"));
                            ui.strong(self.tr("lineage.table.genome_anchor"));
                            ui.strong(self.tr("lineage.table.pattern"));
                            ui.strong(self.tr("lineage.table.action"));
                            ui.end_row();
                            for entry in &table_entries {
                                let row = &entry.row;
                                let node_display = Self::compact_lineage_node_label(&row.node_id, 10);
                                let mut node_response = ui
                                    .allocate_ui_with_layout(
                                        egui::vec2(160.0, ui.spacing().interact_size.y),
                                        egui::Layout::left_to_right(egui::Align::Center),
                                        |ui| {
                                            ui.horizontal(|ui| {
                                                ui.add_space(14.0 * entry.indent_level as f32);
                                                if entry.is_group_representative {
                                                    if let Some(group_id) = entry.group_id.as_ref()
                                                    {
                                                        let collapsed =
                                                            entry.hidden_group_member_count > 0;
                                                        if ui
                                                            .small_button(if collapsed {
                                                                "▸"
                                                            } else {
                                                                "▾"
                                                            })
                                                            .on_hover_text(
                                                                "Collapse/expand this node group",
                                                            )
                                                            .clicked()
                                                        {
                                                            toggle_group_collapse_id =
                                                                Some(group_id.clone());
                                                        }
                                                    }
                                                } else if entry.indent_level > 0 {
                                                    ui.label("↳");
                                                }
                                                ui.add(
                                                    egui::Label::new(
                                                        egui::RichText::new(node_display.clone())
                                                            .monospace(),
                                                    )
                                                    .truncate(),
                                                );
                                            });
                                        },
                                    )
                                    .response
                                    .interact(egui::Sense::click());
                                if node_display != row.node_id {
                                    node_response = node_response.on_hover_text(row.node_id.clone());
                                }
                                let context_row = self.lineage_context_row(
                                    &node_response, std::slice::from_ref(row), Some(row),
                                );
                                node_response.context_menu(|ui| {
                                    if let Some(row) = context_row.as_ref() {
                                        self.render_lineage_group_context_menu(
                                            ui,
                                            &row.node_id,
                                            Some(row),
                                            &leaf_node_ids,
                                            &valid_lineage_node_ids,
                                            &mut persist_workspace_after_frame,
                                        );
                                    } else {
                                        ui.label("This item changed or is no longer visible; reopen its context menu.");
                                    }
                                });
                                if node_response.clicked() {
                                    self.lineage_graph_selected_node_id = Some(row.node_id.clone());
                                    if self.molecular_navigation.show {
                                        workflow_click = Some(row.clone());
                                    }
                                }
                                if self.molecular_navigation.show {
                                    if node_response.hovered() {
                                        self.molecular_navigation.project_hover = Some(row.node_id.clone());
                                    }
                                    if self.molecular_navigation.linked_rows.contains(&row.node_id)
                                        || self.molecular_navigation.hovered_rows.contains(&row.node_id)
                                    {
                                        ui.painter().rect_stroke(node_response.rect, 2.0,
                                            egui::Stroke::new(1.8, super::molecular_navigation_ui::LINK_COLOR),
                                            egui::StrokeKind::Inside);
                                    }
                                }
                                match row.kind {
                                    LineageNodeKind::Arrangement => {
                                        ui.monospace(
                                            row.arrangement_id
                                                .as_deref()
                                                .unwrap_or(&row.seq_id)
                                                .to_string(),
                                        );
                                    }
                                    LineageNodeKind::Macro => {
                                        ui.monospace(
                                            row.macro_instance_id
                                                .as_deref()
                                                .unwrap_or(&row.seq_id)
                                                .to_string(),
                                        );
                                    }
                                    LineageNodeKind::Analysis => {
                                        ui.vertical(|ui| {
                                            ui.monospace(
                                                row.analysis_artifact_id
                                                    .as_deref()
                                                    .unwrap_or(&row.display_name),
                                            );
                                            if ui
                                                .small_button(row.seq_id.clone())
                                                .on_hover_text(
                                                    "Open the query/source sequence in a dedicated window",
                                                )
                                                .clicked()
                                            {
                                                open_seq = Some(row.seq_id.clone());
                                            }
                                        });
                                    }
                                    LineageNodeKind::Sequence => {
                                        let open_response = ui
                                            .button(&row.seq_id)
                                            .on_hover_text("Open this sequence in a dedicated window");
                                        #[cfg(feature = "gui-test-support")]
                                        {
                                            let subject_scope =
                                                crate::gui_test_support::pseudonymous_subject_scope(&[
                                                    &row.seq_id,
                                                ]);
                                            crate::gui_test_support::register_response(
                                                &open_response,
                                                crate::tutorial_gui_semantics::MAIN_PROJECT_SEQUENCE_OPEN,
                                                crate::tutorial_gui_semantics::WINDOW_MAIN,
                                                Some(&subject_scope),
                                                crate::gui_test_support::GuiTestWidgetKind::Button,
                                                false,
                                            );
                                        }
                                        if open_response.clicked() {
                                            open_seq = Some(row.seq_id.clone());
                                        }
                                    }
                                }
                                ui.label(if row.parents.is_empty() {
                                    "-".to_string()
                                } else {
                                    row.parents.join(" + ")
                                });
                                if entry.is_group_representative {
                                    if let Some(group_label) = entry.group_label.as_ref() {
                                        if entry.hidden_group_member_count > 0 {
                                            ui.label(format!(
                                                "{} [{} | {} hidden]",
                                                row.origin, group_label, entry.hidden_group_member_count
                                            ));
                                        } else {
                                            ui.label(format!("{} [{}]", row.origin, group_label));
                                        }
                                    } else {
                                        ui.label(&row.origin);
                                    }
                                } else {
                                    ui.label(&row.origin);
                                }
                                let op_display = Self::compact_lineage_node_label(&row.created_by_op, 11);
                                let is_reopenable_gibson_op =
                                    self.lineage_reopenable_gibson_op_ids.contains(&row.created_by_op);
                                let is_reopenable_pcr_op = self
                                    .lineage_reopenable_pcr_op_seq_ids
                                    .contains_key(&row.created_by_op);
                                if is_reopenable_gibson_op || is_reopenable_pcr_op {
                                    let response = ui.add_sized(
                                        egui::vec2(92.0, ui.spacing().interact_size.y),
                                        egui::Button::new(
                                            egui::RichText::new(op_display.clone()).monospace(),
                                        )
                                        .small(),
                                    );
                                    let response = if is_reopenable_gibson_op {
                                        response.on_hover_text(format!(
                                            "{}\nClick to inspect the Gibson operation DAG; double-click its graph node to reopen the specialist.",
                                            row.created_by_op
                                        ))
                                    } else {
                                        response.on_hover_text(format!(
                                            "{}\nClick to open the PCR Designer for this PCR-related operation.",
                                            row.created_by_op
                                        ))
                                    };
                                    if response.clicked() {
                                        if is_reopenable_gibson_op {
                                            inspect_gibson_operation =
                                                Some(row.created_by_op.clone());
                                        } else {
                                            reopen_pcr_from_operation =
                                                Some(row.created_by_op.clone());
                                        }
                                    }
                                } else {
                                    let op_response = ui
                                        .allocate_ui_with_layout(
                                            egui::vec2(92.0, ui.spacing().interact_size.y),
                                            egui::Layout::left_to_right(egui::Align::Center),
                                            |ui| {
                                                ui.add(
                                                    egui::Label::new(
                                                        egui::RichText::new(op_display.clone())
                                                            .monospace(),
                                                    )
                                                    .truncate(),
                                                )
                                            },
                                        )
                                        .inner;
                                    if op_display != row.created_by_op {
                                        op_response.on_hover_text(row.created_by_op.clone());
                                    }
                                }
                                if row.kind == LineageNodeKind::Arrangement
                                    || row.kind == LineageNodeKind::Macro
                                    || row.kind == LineageNodeKind::Analysis
                                {
                                    ui.label("-");
                                    ui.label("-");
                                } else {
                                    ui.monospace(format!("{} bp", row.length));
                                    ui.label(if row.circular { "circular" } else { "linear" });
                                }
                                match row.kind {
                                    LineageNodeKind::Arrangement => {
                                        ui.label("-");
                                    }
                                    LineageNodeKind::Macro => {
                                        if ui
                                            .button("Inspect")
                                            .on_hover_text(
                                                "Show persistent details for this macro node below",
                                            )
                                            .clicked()
                                        {
                                            self.lineage_graph_selected_node_id =
                                                Some(row.node_id.clone());
                                        }
                                    }
                                    LineageNodeKind::Analysis => {
                                        ui.monospace(
                                            row.analysis_reference_seq_id
                                                .as_ref()
                                                .map(|reference| {
                                                    format!("query={} ref={reference}", row.seq_id)
                                                })
                                                .unwrap_or_else(|| {
                                                    format!("seq={}", row.seq_id)
                                                }),
                                        );
                                    }
                                    LineageNodeKind::Sequence => {
                                        let mut anchor_text = row
                                            .genome_anchor_display
                                            .clone()
                                            .unwrap_or_else(|| "-".to_string());
                                        if row.is_full_genome_sequence {
                                            anchor_text.push_str(" [full chromosome/genome]");
                                        }
                                        let response = ui.monospace(anchor_text);
                                        if let Some(anchor) = &row.genome_anchor_summary {
                                            let strand = anchor.strand.unwrap_or('+');
                                            let mut hover = format!(
                                                "Genome anchor: {}:{}-{} (strand {}, genome '{}')",
                                                anchor.chromosome,
                                                anchor.start_1based,
                                                anchor.end_1based,
                                                strand,
                                                anchor.genome_id
                                            );
                                            if row.is_full_genome_sequence {
                                                hover.push_str(
                                                    "\nCovers full chromosome/genome length in prepared reference.",
                                                );
                                            }
                                            response.on_hover_text(hover);
                                        }
                                    }
                                }
                                if let Some(descriptor) = row.retrieval_descriptor.as_ref() {
                                    let button = ui
                                        .small_button(Self::lineage_retrieval_pattern_label(
                                            descriptor,
                                        ))
                                        .on_hover_text(Self::lineage_retrieval_pattern_tooltip(
                                            descriptor,
                                            row.genome_anchor_summary.as_ref(),
                                        ));
                                    if button.clicked() {
                                        open_lineage_retrieval = Some(descriptor.clone());
                                        self.lineage_graph_selected_node_id =
                                            Some(row.node_id.clone());
                                    }
                                } else {
                                    ui.label("-");
                                }
                                match row.kind {
                                    LineageNodeKind::Arrangement => {
                                        if !row.lane_container_ids.is_empty() {
                                            self.render_open_lanes_menu(
                                                ui,
                                                &row.lane_container_ids,
                                                &mut open_lane_containers,
                                            );
                                        } else {
                                            ui.label("-");
                                        }
                                    }
                                    LineageNodeKind::Macro => {
                                        ui.label("-");
                                    }
                                    LineageNodeKind::Analysis => {
                                        let analysis_payload =
                                            Self::lineage_analysis_open_payload(row);
                                        let (label, hover) = match analysis_payload
                                            .as_ref()
                                            .map(|(kind, _, _)| *kind)
                                        {
                                            Some(LineageAnalysisKind::Dotplot) => (
                                                "Open Dotplot",
                                                "Open the dotplot analysis view for this sequence",
                                            ),
                                            Some(LineageAnalysisKind::FlexibilityTrack) => (
                                                "Open Track",
                                                "Open the flexibility-track analysis view for this sequence",
                                            ),
                                            Some(LineageAnalysisKind::RnaReadInterpretation) => (
                                                "Open RNA-read Mapping",
                                                "Open the RNA-read Mapping workspace on this persisted interpretation report",
                                            ),
                                            Some(LineageAnalysisKind::PrimerDesign) => (
                                                "Open Primer Report",
                                                "Open the PCR Designer on this persisted primer-design report",
                                            ),
                                            Some(LineageAnalysisKind::PrimerSpecificity) => (
                                                "Open Specificity Evidence",
                                                "Open this persisted primer-specificity artifact in PCR Designer, together with its cited design report when available",
                                            ),
                                            Some(LineageAnalysisKind::QpcrDesign) => (
                                                "Open qPCR Report",
                                                "Open the PCR Designer on this persisted qPCR-design report",
                                            ),
                                            Some(LineageAnalysisKind::RestrictionCloningPcrHandoff) => (
                                                "Open Cloning Handoff",
                                                "Open the PCR Designer on this persisted restriction-site cloning handoff",
                                            ),
                                            Some(LineageAnalysisKind::ProteinDerivation) => (
                                                "Open Genome / Transcript / Protein View",
                                                "Open the transcript-native Protein Expert on this persisted protein-derivation artifact",
                                            ),
                                            Some(LineageAnalysisKind::ReverseTranslation) => (
                                                "Open Coding Sequence",
                                                "Open the created coding-DNA product for this persisted reverse-translation artifact",
                                            ),
                                            Some(LineageAnalysisKind::ConstructReasoning) => (
                                                "Open Construct Reasoning",
                                                "Open the sequence window on this persisted construct-reasoning graph",
                                            ),
                                            Some(LineageAnalysisKind::ProteinEvidence) => (
                                                "Review Protein Evidence",
                                                "Open the stored entry and its linked reference candidates",
                                            ),
                                            Some(LineageAnalysisKind::UniprotProjection) => (
                                                "Open UniProt Projection",
                                                "Open the UniProt protein expert on this persisted genome projection",
                                            ),
                                            Some(LineageAnalysisKind::SequencingConfirmation) => (
                                                "Open Confirmation",
                                                "Open the sequencing-confirmation specialist on this persisted report",
                                            ),
                                            None => (
                                                "Open Seq",
                                                "Open the query/source sequence in a dedicated window",
                                            ),
                                        };
                                        ui.horizontal(|ui| {
                                            if ui
                                                .button(label)
                                                .on_hover_text(hover)
                                                .clicked()
                                            {
                                                if let Some((kind, seq_id, artifact_id)) =
                                                    analysis_payload.clone()
                                                {
                                                    open_lineage_analysis =
                                                        Some((kind, seq_id, artifact_id));
                                                } else {
                                                    open_seq = Some(row.seq_id.clone());
                                                }
                                            }
                                            if matches!(
                                                analysis_payload.as_ref().map(|(kind, _, _)| *kind),
                                                Some(LineageAnalysisKind::Dotplot)
                                            ) {
                                                let dotplot_id = row
                                                    .analysis_artifact_id
                                                    .clone()
                                                    .or_else(|| {
                                                        Self::infer_lineage_analysis_artifact_id_from_row(
                                                            row,
                                                        )
                                                    })
                                                    .unwrap_or_default();
                                                if !dotplot_id.trim().is_empty()
                                                    && ui
                                                        .button("Dotplot SVG")
                                                        .on_hover_text(
                                                            "Export this dotplot analysis as an SVG artifact",
                                                        )
                                                        .clicked()
                                                {
                                                    export_lineage_dotplot_svg = Some((
                                                        row.seq_id.clone(),
                                                        dotplot_id,
                                                        row.analysis_reference_seq_id.clone(),
                                                    ));
                                                }
                                            }
                                        });
                                    }
                                    LineageNodeKind::Sequence => {
                                        ui.allocate_ui_with_layout(
                                            egui::vec2(280.0, ui.spacing().interact_size.y),
                                            egui::Layout::left_to_right(egui::Align::Center),
                                            |ui| {
                                                if ui
                                                    .button("Select")
                                                    .on_hover_text(
                                                        "Run candidate selection operation using this sequence as input",
                                                    )
                                                    .clicked()
                                                {
                                                    select_candidate_from = Some(row.seq_id.clone());
                                                }
                                                if ui
                                                    .button("Copy")
                                                    .on_hover_text(
                                                        "Copy this sequence as plain DNA/RNA text",
                                                    )
                                                    .clicked()
                                                {
                                                    self.copy_project_sequence_to_clipboard(
                                                        ui.ctx(),
                                                        &row.seq_id,
                                                        false,
                                                    );
                                                }
                                                if ui
                                                    .button("FASTA")
                                                    .on_hover_text(
                                                        "Copy this sequence as FASTA text",
                                                    )
                                                    .clicked()
                                                {
                                                    self.copy_project_sequence_to_clipboard(
                                                        ui.ctx(),
                                                        &row.seq_id,
                                                        true,
                                                    );
                                                }
                                                if ui
                                                    .button("Remove")
                                                    .on_hover_text(
                                                        "Sequence-removal from lineage table is not yet implemented in engine operations.",
                                                    )
                                                    .clicked()
                                                {
                                                    self.app_status = format!(
                                                        "Remove for '{}' is not yet available",
                                                        row.seq_id
                                                    );
                                                }
                                            },
                                        );
                                    }
                                }
                                ui.end_row();
                            }
                        });
                });
                },
            );
            if let Some(group_id) = toggle_group_collapse_id
                && let Some(group) = self
                    .lineage_node_groups
                    .iter_mut()
                    .find(|group| group.group_id == group_id)
                {
                    group.collapsed = !group.collapsed;
                    persist_workspace_after_frame = true;
                }
        }
        if let Some(selected_node_id) = self.lineage_graph_selected_node_id.as_ref()
            && let Some(selected_row) = graph_rows
                .iter()
                .find(|row| row.node_id == *selected_node_id)
                .cloned()
            {
                if selected_row.kind == LineageNodeKind::Macro {
                    ui.separator();
                    ui.heading("Selected Macro Node");
                    ui.small(format!(
                        "{} ({})",
                        selected_row
                            .macro_instance_id
                            .as_deref()
                            .unwrap_or(&selected_row.node_id),
                        selected_row.display_name
                    ));
                    ui.small(format!(
                        "status={} | template={} | routine={} | ops={}",
                        selected_row.macro_status.as_deref().unwrap_or("ok"),
                        selected_row
                            .macro_template_name
                            .as_deref()
                            .unwrap_or("-"),
                        selected_row
                            .macro_routine_id
                            .as_deref()
                            .unwrap_or("-"),
                        selected_row.macro_op_ids.len()
                    ));
                    if let Some(status_message) = &selected_row.macro_status_message {
                        ui.colored_label(
                            egui::Color32::from_rgb(150, 20, 20),
                            format!("status message: {status_message}"),
                        );
                    }
                    let render_bindings = |ui: &mut Ui,
                                           title: &str,
                                           bindings: &[LineageMacroPortBinding]| {
                        ui.label(title);
                        if bindings.is_empty() {
                            ui.small("- none -");
                            return;
                        }
                        egui::Grid::new(format!(
                            "lineage_macro_bindings_{}_{}",
                            selected_row.node_id, title
                        ))
                        .striped(true)
                        .min_col_width(64.0)
                        .show(ui, |ui| {
                            ui.strong("Port");
                            ui.strong("Kind");
                            ui.strong("Values");
                            ui.end_row();
                            for binding in bindings {
                                ui.monospace(&binding.port_id);
                                ui.label(binding.kind.clone());
                                let values = if binding.values.is_empty() {
                                    "-".to_string()
                                } else {
                                    binding.values.join(", ")
                                };
                                ui.monospace(values);
                                ui.end_row();
                            }
                        });
                    };
                    render_bindings(ui, "Inputs", &selected_row.macro_inputs);
                    render_bindings(ui, "Outputs", &selected_row.macro_outputs);

                    ui.label("Emitted operations");
                    if selected_row.macro_op_ids.is_empty() {
                        ui.small("- none -");
                    } else {
                        egui::Grid::new(format!("lineage_macro_ops_{}", selected_row.node_id))
                            .striped(true)
                            .min_col_width(64.0)
                            .show(ui, |ui| {
                                ui.strong("Op ID");
                                ui.strong("Summary");
                                ui.end_row();
                                for op_id in &selected_row.macro_op_ids {
                                    ui.monospace(op_id);
                                    ui.label(
                                        graph_op_label_by_id
                                            .get(op_id)
                                            .cloned()
                                            .unwrap_or_else(|| "-".to_string()),
                                    );
                                    ui.end_row();
                                }
                            });
                    }

                    let mut output_sequences = selected_row
                        .macro_outputs
                        .iter()
                        .filter(|binding| binding.kind.eq_ignore_ascii_case("sequence"))
                        .flat_map(|binding| binding.values.iter().cloned())
                        .collect::<Vec<_>>();
                    output_sequences.sort();
                    output_sequences.dedup();
                    if !output_sequences.is_empty() {
                        ui.label("Open output sequence");
                        ui.horizontal_wrapped(|ui| {
                            for seq_id in output_sequences {
                                if ui
                                    .small_button(seq_id.clone())
                                    .on_hover_text(
                                        "Open this sequence output in a dedicated sequence window",
                                    )
                                    .clicked()
                                {
                                    open_seq = Some(seq_id);
                                }
                            }
                        });
                    }
                } else if selected_row.kind == LineageNodeKind::Analysis {
                    ui.separator();
                    ui.heading("Selected Analysis Node");
                    let analysis_kind =
                        Self::infer_lineage_analysis_kind_from_row(&selected_row);
                    let kind = analysis_kind
                        .map(LineageAnalysisKind::as_str)
                        .unwrap_or("analysis");
                    ui.small(format!(
                        "{} ({})",
                        Self::infer_lineage_analysis_artifact_id_from_row(&selected_row)
                            .unwrap_or_else(|| selected_row.node_id.clone()),
                        kind
                    ));
                    ui.small(format!("source sequence={}", selected_row.seq_id));
                    if let Some(reference_seq_id) = selected_row.analysis_reference_seq_id.as_deref()
                    {
                        let reference_label = match Self::infer_lineage_analysis_kind_from_row(
                            &selected_row,
                        ) {
                            Some(LineageAnalysisKind::SequencingConfirmation) => "baseline sequence",
                            Some(LineageAnalysisKind::ReverseTranslation) => "product sequence",
                            Some(LineageAnalysisKind::PrimerSpecificity) => "target genome/database",
                            _ => "reference sequence",
                        };
                        ui.small(format!("{reference_label}={reference_seq_id}"));
                    }
                    if let Some(mode) = selected_row.analysis_mode.as_deref() {
                        let mode_label = match Self::infer_lineage_analysis_kind_from_row(
                            &selected_row,
                        ) {
                            Some(LineageAnalysisKind::RnaReadInterpretation) => "profile",
                            Some(LineageAnalysisKind::PrimerDesign)
                            | Some(LineageAnalysisKind::QpcrDesign) => "backend",
                            Some(LineageAnalysisKind::PrimerSpecificity) => "database_kind",
                            Some(LineageAnalysisKind::RestrictionCloningPcrHandoff) => {
                                "handoff_mode"
                            }
                            Some(LineageAnalysisKind::ProteinDerivation) => "derivation_mode",
                            Some(LineageAnalysisKind::ReverseTranslation) => "speed_profile",
                            Some(LineageAnalysisKind::ConstructReasoning) => "objective_id",
                            Some(LineageAnalysisKind::UniprotProjection) => "entry_id",
                            _ => "mode/model",
                        };
                        ui.small(format!("{mode_label}={mode}"));
                    }
                    if analysis_kind == Some(LineageAnalysisKind::Dotplot) {
                        let inspection_provenance =
                            Self::infer_lineage_analysis_artifact_id_from_row(&selected_row)
                                .and_then(|dotplot_id| {
                                    let engine = self.engine.read().ok()?;
                                    engine
                                        .get_dotplot_view(&dotplot_id)
                                        .ok()?
                                        .inspection_provenance
                                });
                        if let Some(citation) = inspection_provenance {
                            let (status_color, status_label) = match citation.status {
                                DotplotInspectionProvenanceStatus::Pass => (
                                    egui::Color32::from_rgb(35, 125, 78),
                                    "PASS",
                                ),
                                DotplotInspectionProvenanceStatus::Fail => (
                                    egui::Color32::from_rgb(180, 45, 45),
                                    "FAIL",
                                ),
                                DotplotInspectionProvenanceStatus::Unknown => (
                                    egui::Color32::from_rgb(166, 109, 20),
                                    "UNKNOWN",
                                ),
                            };
                            ui.horizontal_wrapped(|ui| {
                                ui.small("inspection provenance");
                                ui.colored_label(
                                    status_color,
                                    egui::RichText::new(status_label).strong(),
                                );
                                ui.monospace(format!(
                                    "graph={} | action={}",
                                    citation.graph_id, citation.action_id
                                ));
                            });
                            if !citation.rationale.trim().is_empty() {
                                ui.small("why this inspection");
                                ui.label(citation.rationale.clone());
                            }
                            ui.small(format!(
                                "driving evidence IDs: {}",
                                if citation.driving_evidence_ids.is_empty() {
                                    "-".to_string()
                                } else {
                                    citation.driving_evidence_ids.join(", ")
                                }
                            ));
                            if !citation.verification_reasons.is_empty() {
                                ui.colored_label(
                                    status_color,
                                    format!(
                                        "verification: {}",
                                        citation.verification_reasons.join(" | ")
                                    ),
                                );
                            }
                            let reasoning_node_id = format!(
                                "analysis:construct_reasoning:{}",
                                citation.graph_id
                            );
                            let graph_is_present =
                                valid_lineage_node_ids.contains(&reasoning_node_id);
                            if ui
                                .add_enabled(
                                    graph_is_present,
                                    egui::Button::new("Select Recommending Graph"),
                                )
                                .on_hover_text(if graph_is_present {
                                    "Select the construct-reasoning graph that recommended this inspection"
                                } else {
                                    "The cited construct-reasoning graph is not present in this project"
                                })
                                .clicked()
                            {
                                self.lineage_graph_selected_node_id = Some(reasoning_node_id);
                            }
                        } else {
                            ui.colored_label(
                                egui::Color32::from_rgb(105, 105, 105),
                                egui::RichText::new(
                                    "inspection provenance: MANUAL / NO REASONING CITATION",
                                )
                                .strong(),
                            )
                            .on_hover_text(
                                "No construct-reasoning citation was recorded; this is distinct from a failed citation",
                            );
                        }
                    }
                    if analysis_kind != Some(LineageAnalysisKind::Dotplot)
                        && let Some(status) = selected_row.analysis_status.as_deref()
                    {
                        let status_label = match Self::infer_lineage_analysis_kind_from_row(
                            &selected_row,
                        ) {
                            Some(LineageAnalysisKind::RnaReadInterpretation) => {
                                "report_mode/origin_mode"
                            }
                            Some(LineageAnalysisKind::ReverseTranslation) => "diagnostics",
                            Some(LineageAnalysisKind::ConstructReasoning) => "goal",
                            Some(LineageAnalysisKind::UniprotProjection) => "transcript_filter",
                            Some(LineageAnalysisKind::RestrictionCloningPcrHandoff) => {
                                "compatibility_status"
                            }
                            _ => "status",
                        };
                        ui.small(format!("{status_label}={status}"));
                    }
                    if let Some(points) = selected_row.analysis_point_count {
                        let point_label = match Self::infer_lineage_analysis_kind_from_row(
                            &selected_row,
                        ) {
                            Some(LineageAnalysisKind::RnaReadInterpretation) => {
                                "seed_passed_count"
                            }
                            Some(LineageAnalysisKind::ReverseTranslation) => "translation_table",
                            Some(LineageAnalysisKind::ConstructReasoning) => "evidence_count",
                            Some(LineageAnalysisKind::PrimerSpecificity) => "product_count",
                            _ => "point_count",
                        };
                        ui.small(format!("{point_label}={points}"));
                    }
                    if let Some(bin_count) = selected_row.analysis_bin_count {
                        ui.small(format!("bin_count={bin_count}"));
                    }
                    if let Some(read_count) = selected_row.analysis_read_count {
                        ui.small(format!("read_count={read_count}"));
                    }
                    if let Some(trace_count) = selected_row.analysis_trace_count {
                        ui.small(format!("trace_count={trace_count}"));
                    }
                    if let Some(target_count) = selected_row.analysis_target_count {
                        let count_label = match Self::infer_lineage_analysis_kind_from_row(
                            &selected_row,
                        ) {
                            Some(LineageAnalysisKind::RnaReadInterpretation) => {
                                "target_gene_count"
                            }
                            Some(LineageAnalysisKind::PrimerDesign) => "pair_count",
                            Some(LineageAnalysisKind::PrimerSpecificity) => "assessed_pair_count",
                            Some(LineageAnalysisKind::QpcrDesign) => "assay_count",
                            Some(LineageAnalysisKind::RestrictionCloningPcrHandoff) => {
                                "handoff_count"
                            }
                            Some(LineageAnalysisKind::ProteinDerivation) => "protein_count",
                            Some(LineageAnalysisKind::ReverseTranslation) => "coding_bp",
                            Some(LineageAnalysisKind::ConstructReasoning) => "candidate_count",
                            Some(LineageAnalysisKind::UniprotProjection) => "transcript_count",
                            _ => "target_count",
                        };
                        ui.small(format!("{count_label}={target_count}"));
                    }
                    if let Some(variant_count) = selected_row.analysis_variant_count {
                        let variant_label = match Self::infer_lineage_analysis_kind_from_row(
                            &selected_row,
                        ) {
                            Some(LineageAnalysisKind::RnaReadInterpretation) => {
                                "aligned_read_count"
                            }
                            Some(LineageAnalysisKind::ReverseTranslation) => "protein_aa",
                            Some(LineageAnalysisKind::ConstructReasoning) => "decision_count",
                            Some(LineageAnalysisKind::PrimerSpecificity) => {
                                "failing_off_target_count"
                            }
                            _ => "variant_count",
                        };
                        ui.small(format!("{variant_label}={variant_count}"));
                    }
                    ui.horizontal(|ui| {
                        let analysis_payload =
                            Self::lineage_analysis_open_payload(&selected_row);
                        let inferred_dotplot_id = selected_row
                            .analysis_artifact_id
                            .clone()
                            .or_else(|| {
                                Self::infer_lineage_analysis_artifact_id_from_row(&selected_row)
                            });
                        let open_analysis_button_label = match analysis_payload
                            .as_ref()
                            .map(|(kind, _, _)| *kind)
                        {
                            Some(LineageAnalysisKind::Dotplot) => "Open Dotplot View",
                            Some(LineageAnalysisKind::FlexibilityTrack) => "Open Track View",
                            Some(LineageAnalysisKind::RnaReadInterpretation) => {
                                "Open RNA-read Mapping"
                            }
                            Some(LineageAnalysisKind::PrimerDesign) => "Open Primer Report",
                            Some(LineageAnalysisKind::PrimerSpecificity) => {
                                "Open Specificity Evidence"
                            }
                            Some(LineageAnalysisKind::QpcrDesign) => "Open qPCR Report",
                            Some(LineageAnalysisKind::RestrictionCloningPcrHandoff) => {
                                "Open Cloning Handoff"
                            }
                            Some(LineageAnalysisKind::ProteinDerivation) => {
                                "Open Genome / Transcript / Protein View"
                            }
                            Some(LineageAnalysisKind::ReverseTranslation) => {
                                "Open Coding Sequence"
                            }
                            Some(LineageAnalysisKind::ConstructReasoning) => {
                                "Open Construct Reasoning"
                            }
                            Some(LineageAnalysisKind::ProteinEvidence) => "Review Protein Evidence",
                            Some(LineageAnalysisKind::UniprotProjection) => {
                                "Open UniProt Projection"
                            }
                            Some(LineageAnalysisKind::SequencingConfirmation) => {
                                "Open Confirmation View"
                            }
                            None => "Open Analysis View",
                        };
                        if ui
                            .button(open_analysis_button_label)
                            .on_hover_text("Open this stored analysis or evidence record")
                            .clicked()
                        {
                            if let Some((kind, seq_id, artifact_id)) = analysis_payload.clone() {
                                open_lineage_analysis = Some((kind, seq_id, artifact_id));
                            } else {
                                open_seq = Some(selected_row.seq_id.clone());
                            }
                        }
                        if !selected_row.seq_id.is_empty() && ui
                            .button("Open Source Sequence")
                            .on_hover_text("Open the analysis source sequence")
                            .clicked()
                        {
                            open_seq = Some(selected_row.seq_id.clone());
                        }
                        if let Some(reference_seq_id) =
                            selected_row.analysis_reference_seq_id.as_deref()
                        {
                            let reference_button_label =
                                match Self::infer_lineage_analysis_kind_from_row(&selected_row) {
                                    Some(LineageAnalysisKind::SequencingConfirmation) => {
                                        "Open Baseline Sequence"
                                    }
                                    _ => "Open Reference Sequence",
                                };
                            let reference_hover_text =
                                match Self::infer_lineage_analysis_kind_from_row(&selected_row) {
                                    Some(LineageAnalysisKind::SequencingConfirmation) => {
                                        "Open the baseline/reference sequence used to classify intended edits and reversions"
                                    }
                                    _ => "Open the analysis reference sequence",
                                };
                            if ui
                                .button(reference_button_label)
                                .on_hover_text(reference_hover_text)
                                .clicked()
                            {
                                open_seq = Some(reference_seq_id.to_string());
                            }
                        }
                        if matches!(
                            analysis_payload.as_ref().map(|(kind, _, _)| *kind),
                            Some(LineageAnalysisKind::Dotplot)
                        ) {
                            let dotplot_id = inferred_dotplot_id
                                .as_deref()
                                .map(str::trim)
                                .filter(|value| !value.is_empty())
                                .map(|value| value.to_string());
                            if let Some(dotplot_id) = dotplot_id
                                && ui
                                    .button("Dotplot SVG")
                                    .on_hover_text(
                                        "Export this dotplot analysis as an SVG artifact",
                                    )
                                    .clicked()
                                {
                                    export_lineage_dotplot_svg = Some((
                                        selected_row.seq_id.clone(),
                                        dotplot_id,
                                        selected_row.analysis_reference_seq_id.clone(),
                                    ));
                                }
                        }
                    });
                }
            }
        if !panels.visible() {
            return;
        }
        let splitter_response = lineage_divider(ui, self.tr("lineage.split.resize_graph_containers"));
        if splitter_response.drag_started() {
            self.lineage_main_split_drag_origin =
                Some(graph_area_height / (graph_area_height + container_area_height));
            self.lineage_main_split_drag_start_y =
                ui.input(|i| i.pointer.interact_pos().map(|pos| pos.y));
        }
        let pointer_down = ui.input(|i| i.pointer.primary_down());
        let pointer_y = ui.input(|i| i.pointer.interact_pos().map(|pos| pos.y));
        let splitter_dragging =
            splitter_response.dragged() || (pointer_down && self.lineage_main_split_drag_origin.is_some());
        let splitter_drag_finished = splitter_response.drag_stopped();
        let splitter_drag_active = splitter_dragging || splitter_drag_finished;
        if splitter_drag_active
            && let (Some(drag_origin_split), Some(start_y), Some(current_y)) = (
                self.lineage_main_split_drag_origin,
                self.lineage_main_split_drag_start_y,
                pointer_y,
            ) {
                let drag_delta_y = current_y - start_y;
                let total_height = graph_area_height + container_area_height;
                let drag_base_graph_height =
                    (total_height * drag_origin_split.clamp(0.2, 0.9))
                        .clamp(LINEAGE_MAIN_TOP_PANEL_MIN_HEIGHT, total_height - panels.lower_minimum());
                let next_graph_height =
                    (drag_base_graph_height + drag_delta_y)
                        .clamp(LINEAGE_MAIN_TOP_PANEL_MIN_HEIGHT, total_height - panels.lower_minimum());
                if (next_graph_height - graph_area_height).abs() > f32::EPSILON {
                    graph_area_height = next_graph_height;
                    container_area_height = total_height - graph_area_height;
                    self.lineage_main_split_fraction = (graph_area_height / total_height).clamp(0.2, 0.9);
                }
            }
        if splitter_drag_finished || (!pointer_down && self.lineage_main_split_drag_origin.is_some()) {
            self.lineage_main_split_drag_origin = None;
            self.lineage_main_split_drag_start_y = None;
            persist_workspace_after_frame = true;
        }
        let container_panel_width = ui.available_width().max(1.0);
        let (containers_panel_height, mut arrangements_panel_height, visible_subsplit) =
            if panels.both() {
                Self::normalized_lineage_container_subpanel_heights(
                    container_area_height, container_arrangement_split_fraction,
                )
            } else {
                (container_area_height, container_area_height, container_arrangement_split_fraction)
            };
        if panels.containers {
            ui.allocate_ui_with_layout(
                egui::vec2(container_panel_width, containers_panel_height),
                egui::Layout::top_down(egui::Align::Min),
                |ui| {
                    ui.set_min_width(container_panel_width);
                    ui.set_max_width(container_panel_width);
                    ui.strong(self.tr("lineage.containers.heading"))
                        .on_hover_text(self.tr("lineage.containers.description"));
                    egui::ScrollArea::horizontal()
                        .id_salt("lineage_container_grid_scroll")
                        .auto_shrink([false, false])
                        .show(ui, |ui| {
                            use egui_extras::{Column, TableBuilder};
                            scroll_input_policy::apply_scrollarea_keyboard_navigation(
                                ui,
                                scroll_input_policy::DEFAULT_SCROLLAREA_KEYBOARD_STEP,
                            );
                            let row_height = ui.spacing().interact_size.y;
                            ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Extend);
                            TableBuilder::new(ui)
                                .id_salt("container_table")
                                .striped(true)
                                .auto_shrink([false, false])
                                .min_scrolled_height(row_height)
                                .cell_layout(egui::Layout::left_to_right(egui::Align::Center))
                                .column(Column::initial(116.0).at_least(76.0).clip(true).resizable(true))
                                .column(Column::auto())
                                .column(Column::auto())
                                .column(Column::auto())
                                .column(Column::auto())
                                .column(Column::remainder().at_least(100.0).clip(true))
                                .header(row_height, |mut header| {
                                    for key in [
                                        "lineage.containers.table.container",
                                        "lineage.containers.table.kind",
                                        "lineage.containers.table.contents",
                                        "lineage.containers.table.members",
                                        "lineage.containers.table.action",
                                        "lineage.containers.table.representative",
                                    ] {
                                        header.col(|ui| {
                                            let title = self.tr(key);
                                            ui.add(egui::Label::new(egui::RichText::new(&title).strong()).truncate());
                                        });
                                    }
                                })
                                .body(|body| {
                                    body.rows(row_height, self.lineage_containers.len(), |mut row| {
                                        let c = &self.lineage_containers[row.index()];
                                        row.col(|ui| lineage_id_cell(ui, &c.container_id));
                                        row.col(|ui| { ui.label(&c.kind); });
                                        row.col(|ui| {
                                            let exclusive = c.declared_contents_exclusive;
                                            let mode = self.tr(if exclusive { "lineage.home.declared" } else { "lineage.home.subset" });
                                            let hint = |all| self.tr(if all { "lineage.home.declared_hint" } else { "lineage.home.subset_hint" });
                                            ui.push_id(&c.container_id, |ui| {
                                                ui.menu_button(format!("{mode} ▾"), |ui| {
                                                    let action = self.tr(if exclusive { "lineage.home.mark_subset" } else { "lineage.home.mark_all" });
                                                    if ui.button(action)
                                                        .on_hover_text(hint(!exclusive))
                                                        .clicked()
                                                    {
                                                        set_container_exclusivity = Some((c.container_id.clone(), !exclusive));
                                                        ui.close();
                                                    }
                                                }).response.on_hover_text(hint(exclusive));
                                            });
                                        });
                                        row.col(|ui| { ui.monospace(c.member_count.to_string()); });
                                        row.col(|ui| {
                                            if c.member_count > 1 {
                                                if ui
                                                    .button(self.tr("lineage.action.open_pool"))
                                                    .on_hover_text(self.tr("lineage.home.open_pool"))
                                                    .clicked()
                                                {
                                                    open_pool = Some((
                                                        c.representative.clone(),
                                                        c.members.clone(),
                                                    ));
                                                }
                                            } else if !c.representative.is_empty() {
                                                if ui
                                                    .button(self.tr("lineage.action.open_seq"))
                                                    .on_hover_text(self.tr("lineage.home.open_seq"))
                                                    .clicked()
                                                {
                                                    open_seq = Some(c.representative.clone());
                                                }
                                            } else {
                                                ui.label("-");
                                            }
                                            if c.member_count > 0
                                                && ui
                                                    .button(self.tr("lineage.action.gel_svg"))
                                                    .on_hover_text(
                                                        "Export a serial gel lane for this container",
                                                    )
                                                    .clicked()
                                            {
                                                export_container_gel = Some((
                                                    c.container_id.clone(),
                                                    vec![c.container_id.clone()],
                                                ));
                                            }
                                            let pool_export_readiness =
                                                container_pool_export_readiness(
                                                    &c.kind,
                                                    c.member_count,
                                                    c.declared_contents_exclusive,
                                                );
                                            let pool_export = ui
                                                .add_enabled(
                                                    pool_export_readiness.is_ok(),
                                                    egui::Button::new(
                                                        self.tr("lineage.action.export_pool"),
                                                    ),
                                                )
                                                .on_hover_text(
                                                    pool_export_readiness.err().unwrap_or(
                                                        "Export this physical container as one GENtle pool artifact",
                                                    ),
                                                );
                                            if pool_export.clicked() {
                                                export_container_pool = Some(c.container_id.clone());
                                            }
                                        });
                                        row.col(|ui| lineage_id_cell(ui, &c.representative));
                                    });
                                });
                        });
                },
            );
        }
        if !panels.arrangements {
            return;
        }
        if panels.both() {
            let sub_split_response = lineage_divider(ui, self.tr("lineage.split.resize_containers_arrangements"));
            if sub_split_response.drag_started() {
                self.lineage_container_arrangement_split_drag_origin =
                    Some(visible_subsplit);
                self.lineage_container_arrangement_split_drag_start_y =
                    ui.input(|i| i.pointer.interact_pos().map(|pos| pos.y));
            }
            let sub_pointer_down = ui.input(|i| i.pointer.primary_down());
            let sub_pointer_y = ui.input(|i| i.pointer.interact_pos().map(|pos| pos.y));
            let sub_split_dragging = sub_split_response.dragged()
                || (sub_pointer_down && self.lineage_container_arrangement_split_drag_origin.is_some());
            let sub_split_finished = sub_split_response.drag_stopped();
            let sub_split_active_drag = sub_split_dragging || sub_split_finished;
            if sub_split_active_drag
                && let (Some(drag_origin_split), Some(start_y), Some(current_y)) = (
                    self.lineage_container_arrangement_split_drag_origin,
                    self.lineage_container_arrangement_split_drag_start_y,
                    sub_pointer_y,
                ) {
                    let drag_delta_y = current_y - start_y;
                    let total_height = (containers_panel_height + arrangements_panel_height).max(160.0);
                    let drag_base_containers_height =
                        (total_height * drag_origin_split.clamp(0.2, 0.8)).clamp(80.0, total_height - 80.0);
                    let next_containers_height =
                        (drag_base_containers_height + drag_delta_y).clamp(80.0, total_height - 80.0);
                    if (next_containers_height - containers_panel_height).abs() > f32::EPSILON {
                        arrangements_panel_height = total_height - next_containers_height;
                        container_arrangement_split_fraction =
                            (next_containers_height / total_height).clamp(0.2, 0.8);
                    }
                }
            if sub_split_finished
                || (!sub_pointer_down
                    && self.lineage_container_arrangement_split_drag_origin.is_some())
            {
                self.lineage_container_arrangement_split_drag_origin = None;
                self.lineage_container_arrangement_split_drag_start_y = None;
                persist_workspace_after_frame = true;
            }
        }

        ui.allocate_ui_with_layout(
            egui::vec2(container_panel_width, arrangements_panel_height),
            egui::Layout::top_down(egui::Align::Min),
            |ui| {
                ui.set_min_width(container_panel_width);
                ui.set_max_width(container_panel_width);
                ui.horizontal_wrapped(|ui| {
                    ui.strong(self.tr("lineage.arrangements.heading"))
                        .on_hover_text(self.tr("lineage.arrangements.description"));
                    ui.label(self.tr("lineage.arrangements.label_preset"));
                    egui::ComboBox::from_id_salt("arrangement_label_sheet_preset_combo")
                        .selected_text(Self::rack_label_sheet_preset_label(
                            self.rack_label_sheet_preset,
                        ))
                        .show_ui(ui, |ui| {
                            for preset in [
                                RackLabelSheetPreset::CompactCards,
                                RackLabelSheetPreset::PrintA4,
                                RackLabelSheetPreset::WideCards,
                            ] {
                                ui.selectable_value(
                                    &mut self.rack_label_sheet_preset,
                                    preset,
                                    Self::rack_label_sheet_preset_label(preset),
                                );
                            }
                        }).response.on_hover_text(self.tr("lineage.home.labels_hint"));
                    ui.label(self.tr("lineage.arrangements.carrier_preset"));
                    egui::ComboBox::from_id_salt("arrangement_carrier_label_preset_combo")
                        .selected_text(Self::rack_carrier_label_preset_label(
                            self.rack_carrier_label_preset,
                        ))
                        .show_ui(ui, |ui| {
                            for preset in [
                                RackCarrierLabelPreset::FrontStripAndCards,
                                RackCarrierLabelPreset::FrontStripOnly,
                                RackCarrierLabelPreset::ModuleCardsOnly,
                            ] {
                                ui.selectable_value(
                                    &mut self.rack_carrier_label_preset,
                                    preset,
                                    Self::rack_carrier_label_preset_label(preset),
                                );
                            }
                        }).response.on_hover_text(self.tr("lineage.home.carrier_hint"));
                });
                egui::ScrollArea::both()
                    .id_salt("lineage_arrangement_grid_scroll")
                    .auto_shrink([false, false])
                    .min_scrolled_height(32.0)
                    .max_height(ui.available_height())
                    .show(ui, |ui| {
                        scroll_input_policy::apply_scrollarea_keyboard_navigation(
                            ui,
                            scroll_input_policy::DEFAULT_SCROLLAREA_KEYBOARD_STEP,
                        );
                        if self.lineage_arrangements.is_empty() {
                            ui.label(self.tr("lineage.arrangements.none"));
                        } else {
                            let arrangement_rows = self.lineage_arrangements.clone();
                            egui::Grid::new("arrangement_grid")
                                .striped(true)
                                .show(ui, |ui| {
                                    ui.strong(self.tr("lineage.arrangements.table.arrangement"));
                                    ui.strong(self.tr("lineage.arrangements.table.mode"));
                                    ui.strong(self.tr("lineage.arrangements.table.name"));
                                    ui.strong(self.tr("lineage.arrangements.table.lanes"));
                                    ui.strong(self.tr("lineage.arrangements.table.lane_containers"));
                                    ui.strong(self.tr("lineage.arrangements.table.ladders"));
                                    ui.strong(self.tr("lineage.arrangements.table.rack"));
                                    ui.strong(self.tr("lineage.arrangements.table.action"));
                                    ui.end_row();
                                    for arrangement in &arrangement_rows {
                                        ui.monospace(&arrangement.arrangement_id);
                                        ui.label(format!("{:?}", arrangement.mode));
                                        ui.label(if arrangement.name.trim().is_empty() {
                                            "-".to_string()
                                        } else {
                                            arrangement.name.clone()
                                        });
                                        ui.monospace(arrangement.lane_count.to_string());
                                        ui.label(if arrangement.lane_container_ids.is_empty() {
                                            "-".to_string()
                                        } else {
                                            arrangement.lane_container_ids.join(", ")
                                        });
                                        ui.label(if arrangement.ladders.is_empty() {
                                            "auto".to_string()
                                        } else {
                                            arrangement.ladders.join(", ")
                                        });
                                        ui.label(
                                            arrangement
                                                .default_rack_id
                                                .clone()
                                                .unwrap_or_else(|| "draft on demand".to_string()),
                                        );
                                        ui.horizontal(|ui| {
                                            let gel_blocker = Self::arrangement_gel_readiness(
                                                &arrangement.arrangement_id,
                                                &arrangement.mode,
                                            )
                                            .err()
                                            .map(|error| error.message);
                                            let preview_response = ui.add_enabled(
                                                gel_blocker.is_none(),
                                                egui::Button::new(
                                                    self.tr("lineage.action.preview_gel"),
                                                ),
                                            );
                                            let preview_response = match &gel_blocker {
                                                Some(detail) => preview_response
                                                    .on_disabled_hover_text(detail),
                                                None => preview_response.on_hover_text(
                                                    "Open an in-app gel preview where left/right ladder choices update the visual result together",
                                                ),
                                            };
                                            if preview_response.clicked() {
                                                open_arrangement_gel_preview =
                                                    Some(arrangement.arrangement_id.clone());
                                            }
                                            let export_response = ui.add_enabled(
                                                gel_blocker.is_none(),
                                                egui::Button::new(
                                                    self.tr("lineage.action.export_gel"),
                                                ),
                                            );
                                            let export_response = match &gel_blocker {
                                                Some(detail) => export_response
                                                    .on_disabled_hover_text(detail),
                                                None => export_response.on_hover_text(
                                                    "Export one serial gel using this arrangement",
                                                ),
                                            };
                                            if export_response.clicked() {
                                                let stem = if arrangement.name.trim().is_empty() {
                                                    arrangement.arrangement_id.clone()
                                                } else {
                                                    arrangement.name.clone()
                                                };
                                                export_arrangement_gel = Some((
                                                    stem,
                                                    arrangement.arrangement_id.clone(),
                                                ));
                                            }
                                            if !arrangement.lane_container_ids.is_empty() {
                                                self.render_open_lanes_menu(
                                                    ui,
                                                    &arrangement.lane_container_ids,
                                                    &mut open_lane_containers,
                                                );
                                            }
                                            if ui
                                                .button(self.tr("lineage.action.open_rack"))
                                                .on_hover_text(
                                                    "Open the linked physical rack draft for this arrangement, creating the default one when needed",
                                                )
                                                .clicked()
                                            {
                                                self.open_arrangement_rack_dialog(
                                                    &arrangement.arrangement_id,
                                                );
                                            }
                                            if ui
                                                .button(self.tr("lineage.action.preview_labels"))
                                                .on_hover_text(
                                                    "Open an in-app preview of the deterministic label sheet for this arrangement from its linked rack draft before exporting it",
                                                )
                                                .clicked()
                                            {
                                                self.open_arrangement_labels_preview_dialog(
                                                    &arrangement.arrangement_id,
                                                );
                                            }
                                            if ui
                                                .button(self.tr("lineage.action.carrier_svg"))
                                                .on_hover_text(
                                                    "Export carrier-matched front-strip and module-label SVGs for this arrangement from its linked rack draft using the current physical template",
                                                )
                                                .clicked()
                                            {
                                                self.prompt_export_arrangement_carrier_labels_svg(
                                                    &arrangement.arrangement_id,
                                                );
                                            }
                                            if !self.lineage_racks.is_empty()
                                                && ui
                                                    .button(self.tr("lineage.action.place_on_existing_rack"))
                                                    .on_hover_text(
                                                        "Append this arrangement as one contiguous block onto another saved rack",
                                                    )
                                                    .clicked()
                                            {
                                                self.open_place_arrangement_on_rack_dialog(
                                                    &arrangement.arrangement_id,
                                                );
                                            }
                                        });
                                        ui.end_row();
                                    }
                                });
                        }
                    });
            },
        );
            });

        if let Some((stem, container_ids)) = export_container_gel.take() {
            self.prompt_export_serial_gel_svg(&stem, Some(container_ids), None, None, None);
        }
        if let Some(container_id) = export_container_pool.take() {
            self.prompt_export_container_pool(&container_id);
        }
        if let Some((container_id, exclusive)) = set_container_exclusivity.take() {
            let update_result = {
                self.engine.write().unwrap().apply(
                    Operation::SetContainerDeclaredContentsExclusive {
                        container_id: container_id.clone(),
                        exclusive,
                    },
                )
            };
            match update_result {
                Ok(op_result) => {
                    self.app_status = op_result.messages.first().cloned().unwrap_or_else(|| {
                        format!(
                            "Updated container '{}' contents mode to {}",
                            container_id,
                            if exclusive {
                                "declared-only"
                            } else {
                                "known-subset"
                            }
                        )
                    });
                    self.lineage_cache_valid = false;
                    self.refresh_lineage_cache_if_needed();
                }
                Err(err) => {
                    self.app_status = format!(
                        "Could not update container '{}' contents mode: {}",
                        container_id, err.message
                    );
                }
            }
        }
        if let Some((stem, arrangement_id)) = export_arrangement_gel.take() {
            self.prompt_export_serial_gel_svg(&stem, None, Some(arrangement_id), None, None);
        }
        if let Some(arrangement_id) = open_arrangement_gel_preview.take() {
            self.open_arrangement_gel_preview_dialog(&arrangement_id);
        }
        if let Some((seq_id, dotplot_id, reference_seq_id)) = export_lineage_dotplot_svg.take() {
            self.prompt_export_dotplot_svg_from_lineage(
                &seq_id,
                &dotplot_id,
                reference_seq_id.as_deref(),
            );
        }
        if request_open_sequence {
            self.prompt_open_sequence();
        }
        if request_export_lineage_svg {
            self.prompt_export_lineage_svg();
        }
        if let Some(container_ids) = open_lane_containers.take() {
            for container_id in &container_ids {
                if let Some(container_row) = self
                    .lineage_containers
                    .iter()
                    .find(|row| row.container_id == *container_id)
                    .cloned()
                {
                    if container_row.member_count > 1 {
                        self.open_pool_window_compact(
                            &container_row.representative,
                            container_row.members.clone(),
                        );
                    } else if !container_row.representative.is_empty() {
                        self.open_sequence_window_compact(&container_row.representative);
                    }
                }
            }
        }

        if (self.lineage_graph_zoom - graph_zoom).abs() > 0.0001 {
            self.lineage_graph_zoom = graph_zoom;
            persist_workspace_after_frame = true;
        }
        // Focusing the canvas and automatically hiding empty panes are transient.
        // Never replace a saved split with the dimensions of a maximized view.
        if panels.visible() {
            self.lineage_graph_area_height = graph_area_height;
            self.lineage_container_area_height = container_area_height;
        }
        if panels.both() {
            self.lineage_container_arrangement_split_fraction =
                container_arrangement_split_fraction;
        }
        if self.lineage_graph_compact_labels != graph_compact_labels {
            self.lineage_graph_compact_labels = graph_compact_labels;
            persist_workspace_after_frame = true;
        }
        // Panning, inertia and restored scroll offsets are observations, not edits.
        // The current offset still travels with an explicit workspace change.
        self.lineage_graph_scroll_offset = graph_scroll_offset;
        self.render_lineage_node_rename_window(ui.ctx(), &mut persist_workspace_after_frame);
        self.render_lineage_node_remove_confirm_window(
            ui.ctx(),
            &mut persist_workspace_after_frame,
        );
        if persist_workspace_after_frame {
            self.persist_lineage_graph_workspace_to_state();
        }

        if let Some(input) = select_candidate_from {
            let criterion = format!("gui_lineage_select:{input}");
            let result = self
                .engine
                .write()
                .unwrap()
                .apply(Operation::SelectCandidate {
                    input: input.clone(),
                    criterion,
                    output_id: None,
                });
            if let Ok(op_result) = result
                && let Some(seq_id) = op_result.created_seq_ids.first()
            {
                open_seq = Some(seq_id.clone());
            }
        }

        if let Some(row) = workflow_click {
            self.follow_molecular_lineage_row(&row);
        }
        if let Some(descriptor) = open_lineage_retrieval {
            self.open_lineage_retrieval_descriptor(&descriptor);
        }
        if let Some((kind, seq_id, artifact_id)) = open_lineage_analysis {
            self.open_lineage_analysis_artifact(kind, &seq_id, &artifact_id);
        }
        if let Some(op_id) = inspect_gibson_operation
            && !self.open_molecular_navigation_for_operation(&op_id, None)
        {
            self.app_status = format!(
                "Operation '{}' has no inspectable molecular operation graph",
                op_id
            );
        }
        if let Some(op_id) = reopen_gibson_from_operation {
            match self.reopen_gibson_specialist_from_operation(&op_id) {
                Ok(true) => {}
                Ok(false) => {
                    self.app_status = format!(
                        "Operation '{}' does not carry a reopenable Gibson plan payload",
                        op_id
                    );
                }
                Err(err) => {
                    self.app_status = format!(
                        "Could not reopen Gibson specialist from operation '{}': {}",
                        op_id, err
                    );
                }
            }
        }
        if let Some(op_id) = reopen_pcr_from_operation {
            match self.reopen_pcr_designer_from_operation(&op_id) {
                Ok(true) => {}
                Ok(false) => {
                    self.app_status = format!(
                        "Operation '{}' does not carry a reopenable PCR template context",
                        op_id
                    );
                }
                Err(err) => {
                    self.app_status = format!(
                        "Could not open PCR Designer from operation '{}': {}",
                        op_id, err
                    );
                }
            }
        }
        if let Some(seq_id) = open_seq {
            if !self.try_open_rna_panel_graph_node(&seq_id) {
                self.open_sequence_window(&seq_id);
            }
        }
        if let Some((representative, pool_members)) = open_pool {
            self.open_pool_window(&representative, pool_members);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{
        ContainerRow, GENtleApp, LINEAGE_DIVIDER_HEIGHT, LineageContextSubject, LineagePanels,
        ProjectOverviewTarget, clipped_semantic_interaction_rect, container_pool_export_readiness,
        lineage_column_spacing,
    };
    use eframe::egui;

    #[test]
    fn lineage_home_allocates_height_only_to_populated_panels_and_their_handles() {
        let available = 640.0;
        let spacing = 4.0;
        for containers in [false, true] {
            for arrangements in [false, true] {
                let panels = LineagePanels {
                    containers,
                    arrangements,
                };
                let count = u8::from(containers) + u8::from(arrangements);
                for split in [0.2, 0.65, 0.9] {
                    let (top, lower) = panels.heights(available, spacing, split);
                    let handles = f32::from(count) * (LINEAGE_DIVIDER_HEIGHT + 2.0 * spacing);
                    assert!((top + lower + handles - available).abs() < 0.01);
                    match count {
                        0 => assert_eq!((top, lower), (available, 0.0)),
                        1 => assert!(lower >= 120.0),
                        _ => assert!(lower >= 160.0),
                    }
                }
                let (top, lower) = panels.heights(80.0, spacing, 0.9);
                assert!(top >= super::LINEAGE_MAIN_TOP_PANEL_MIN_HEIGHT);
                assert_eq!(lower, [0.0, 120.0, 160.0][usize::from(count)]);
            }
        }
    }

    // Synthetic cached rows; no project file, native window or screen capture.
    fn home_with_long_ids() -> GENtleApp {
        let mut app = GENtleApp::default();
        app.i18n = crate::i18n::I18n::for_test_language(crate::i18n::UiLanguage::EnGb);
        app.current_project_path = Some(format!("{}.gentle.json", "project_".repeat(50)));
        app.refresh_lineage_cache_if_needed();
        let id = "representative_".repeat(50);
        app.lineage_containers = vec![ContainerRow {
            container_id: "container_".repeat(50),
            kind: "Pool".into(),
            declared_contents_exclusive: true,
            member_count: 2,
            representative: id.clone(),
            members: vec![id, "second".into()],
        }];
        app
    }

    #[test]
    fn lineage_home_uses_a_single_header_and_keeps_actions_ahead_of_long_ids() {
        fn find(shape: &egui::epaint::Shape, label: &str) -> Option<egui::Rect> {
            match shape {
                egui::epaint::Shape::Text(text) if text.galley.job.text == label => {
                    Some(egui::Rect::from_min_size(text.pos, text.galley.size()))
                }
                egui::epaint::Shape::Vec(children) => children.iter().find_map(|s| find(s, label)),
                _ => None,
            }
        }
        let mut app = home_with_long_ids();
        for width in [420.0, 1100.0] {
            let ctx = egui::Context::default();
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(width, 720.0),
                )),
                ..Default::default()
            };
            ctx.run_ui(input.clone(), |ui| app.render_main_lineage(ui))
                .drop_without_applying_deltas();
            let output = ctx.run_ui(input, |ui| app.render_main_lineage(ui));
            let rect = |label: &str| {
                output
                    .shapes
                    .iter()
                    .find_map(|s| find(&s.shape, label))
                    .unwrap_or_else(|| panic!("missing {label} at {width}"))
            };
            let title = rect(&app.current_project_display_name());
            let menu = rect(if width < 500.0 {
                "Overview ▾"
            } else {
                "Containers 1"
            });
            assert!(title.y_range().intersects(menu.y_range()));
            assert!(title.right() <= menu.left() && menu.right() <= width);
            if width > 1000.0 {
                let action = rect("Export Pool");
                let id = rect(&app.lineage_containers[0].representative);
                assert!(action.right() < id.left() && id.right() <= width);
                assert!(action.y_range().intersects(id.y_range()));
            }
            output.drop_without_applying_deltas();
        }
    }

    #[test]
    fn lineage_home_project_name_shows_help_and_supports_keyboard_editing() {
        let mut app = GENtleApp::default();
        app.i18n = crate::i18n::I18n::for_test_language(crate::i18n::UiLanguage::DeDe);
        let original = app.current_project_display_name();
        let revision = app.current_state_change_stamp();
        let ctx = egui::Context::default();
        for theme in [egui::Theme::Light, egui::Theme::Dark] {
            ctx.style_mut_of(theme, |style| {
                style.interaction.tooltip_delay = 0.0;
                style.interaction.show_tooltips_only_when_still = false;
                style.animation_time = 0.0;
            });
        }
        let frame = |app: &mut GENtleApp, events| {
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(420.0, 600.0),
                )),
                events,
                ..Default::default()
            };
            let output = ctx.run_ui(input, |ui| {
                app.handle_root_keyboard_shortcuts(ui.ctx());
                assert!(!app.render_lineage_header(ui));
                app.render_project_rename_dialog(ui.ctx());
            });
            let texts = output
                .shapes
                .iter()
                .filter_map(|s| match &s.shape {
                    egui::epaint::Shape::Text(t) => {
                        Some((t.galley.job.text.clone(), t.visual_bounding_rect().center()))
                    }
                    _ => None,
                })
                .collect::<Vec<_>>();
            output.drop_without_applying_deltas();
            texts
        };
        let key = |key, modifiers| egui::Event::Key {
            key,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers,
        };
        frame(&mut app, vec![]);
        let pos = frame(&mut app, vec![])
            .into_iter()
            .find(|(text, _)| text == &original)
            .expect("visible project name")
            .1;
        frame(&mut app, vec![egui::Event::PointerMoved(pos)]);
        let hover = frame(&mut app, vec![]);
        assert!(hover.iter().any(|(text, _)| {
            text.contains("Datei > Projekt umbenennen...")
                && text.contains("Einstellungen > Konfiguration...")
        }));
        for pressed in [true, false] {
            frame(
                &mut app,
                vec![
                    egui::Event::PointerMoved(pos),
                    egui::Event::PointerButton {
                        pos,
                        button: egui::PointerButton::Primary,
                        pressed,
                        modifiers: Default::default(),
                    },
                ],
            );
        }
        assert_eq!(app.project_name_edit.as_ref().unwrap().draft, original);
        frame(&mut app, vec![egui::Event::Text("Entwurf".into())]);
        assert_eq!(app.project_name_edit.as_ref().unwrap().draft, "Entwurf");
        let status = app.app_status.clone();
        frame(&mut app, vec![key(egui::Key::Z, egui::Modifiers::COMMAND)]);
        assert_eq!(app.app_status, status);
        frame(
            &mut app,
            vec![key(egui::Key::Escape, egui::Modifiers::NONE)],
        );
        assert!(app.project_name_edit.is_none());
        assert_eq!(app.current_state_change_stamp(), revision);
        assert_eq!(app.current_project_display_name(), original);

        app.begin_project_rename();
        frame(&mut app, vec![]);
        frame(&mut app, vec![egui::Event::Text("Versuch".into())]);
        frame(&mut app, vec![key(egui::Key::Enter, egui::Modifiers::NONE)]);
        assert!(app.project_name_edit.is_none());
        assert_eq!(app.current_project_display_name(), "Versuch");
        assert!(app.is_project_dirty());
    }

    #[test]
    fn lineage_home_empty_graph_points_to_localized_project_actions() {
        use crate::i18n::{I18n, UiLanguage};
        for language in [UiLanguage::DeDe, UiLanguage::EnGb] {
            let mut app = GENtleApp::default();
            app.i18n = I18n::for_test_language(language);
            let ctx = egui::Context::default();
            let output = ctx.run_ui(egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO, egui::vec2(420.0, 600.0),
                )),
                ..Default::default()
            }, |ui| app.render_main_lineage(ui));
            let file = app.tr("menu.file");
            for label in [
                app.tr("lineage.home.edit_sequences"),
                app.tr("menu.file.open_sequence"),
                app.tr("lineage.home.empty"),
                format!("{file} > {}", app.tr("menu.file.open_project")),
                format!("{file} > {}", app.tr("menu.file.open_tutorial_project")),
            ] {
                assert!(
                    output.shapes.iter().any(|s| matches!(&s.shape,
                        egui::epaint::Shape::Text(t) if t.galley.job.text == label
                            && s.clip_rect.contains_rect(t.visual_bounding_rect())
                    )),
                    "{label}"
                );
            }
            output.drop_without_applying_deltas();
        }
    }

    #[test]
    fn lineage_home_open_sequence_receives_the_click_over_the_graph_canvas() {
        let app = GENtleApp::default();
        let ctx = egui::Context::default();
        let frame = |events| {
            let mut action = None;
            let input = egui::RawInput {
                events,
                ..Default::default()
            };
            ctx.run_ui(input, |ui| {
                let (canvas, _) =
                    ui.allocate_painter(egui::vec2(420.0, 300.0), egui::Sense::click_and_drag());
                let button = app.render_empty_lineage_graph(ui, canvas.rect);
                assert!(!canvas.clicked());
                action = Some((button.rect.center(), button.clicked()));
            })
            .drop_without_applying_deltas();
            action.unwrap()
        };
        let (pos, clicked) = frame(vec![]);
        assert!(!clicked);
        for pressed in [true, false] {
            let (_, clicked) = frame(vec![
                egui::Event::PointerMoved(pos),
                egui::Event::PointerButton {
                    pos,
                    button: egui::PointerButton::Primary,
                    pressed,
                    modifiers: Default::default(),
                },
            ]);
            assert_eq!(clicked, !pressed);
        }
    }

    #[test]
    fn lineage_home_hidden_panels_keep_workspace_preferences_and_can_be_recalled() {
        let mut app = home_with_long_ids();
        app.lineage_main_split_fraction = 0.62;
        app.lineage_container_arrangement_split_fraction = 0.43;
        app.lineage_graph_scroll_offset = egui::vec2(0.0, 40.0);
        let heights = (
            app.lineage_graph_area_height,
            app.lineage_container_area_height,
        );
        let revision = app.current_state_change_stamp();
        let ctx = egui::Context::default();
        for graph in [true, false] {
            app.lineage_graph_view = graph;
            app.lineage_panels_hidden = true;
            ctx.run_ui(egui::RawInput::default(), |ui| app.render_main_lineage(ui))
                .drop_without_applying_deltas();
            assert_eq!(app.lineage_main_split_fraction, 0.62);
            assert_eq!(app.lineage_container_arrangement_split_fraction, 0.43);
            assert_eq!(
                (
                    app.lineage_graph_area_height,
                    app.lineage_container_area_height
                ),
                heights
            );
            assert_eq!(app.current_state_change_stamp(), revision);
        }
        app.focus_project_overview_target(ProjectOverviewTarget::Containers);
        assert!(!app.lineage_panels_hidden);
    }

    #[test]
    fn lineage_home_compacts_even_short_workflows_at_character_boundaries() {
        let label = "0123456789abcdeføghijklmnop: long detail";
        assert_eq!(
            GENtleApp::compact_lineage_op_label(label),
            "0123456789abcdefø..."
        );
    }

    #[test]
    fn closed_lineage_context_clears_only_its_stored_subject() {
        // Synthetic popup state, recreated in memory without native windows or captures.
        let app = GENtleApp::default();
        let ctx = egui::Context::default();
        ctx.run_ui(egui::RawInput::default(), |ui| {
            let response = ui.allocate_response(egui::vec2(100.0, 50.0), egui::Sense::click());
            let id = response.id.with("lineage_context_subject");
            let unrelated_id = response.id.with("unrelated_popup_state");
            response.ctx.data_mut(|data| {
                data.insert_temp(unrelated_id, 7usize);
            });
            assert!(app.lineage_context_row(&response, &[], None).is_none());
            response.ctx.data_mut(|data| {
                data.insert_temp(
                    id,
                    LineageContextSubject {
                        engine: std::sync::Arc::downgrade(&app.engine),
                        node_id: Some("closed_node".into()),
                    },
                );
            });
            assert!(app.lineage_context_row(&response, &[], None).is_none());
            response.ctx.data(|data| {
                assert!(data.get_temp::<LineageContextSubject>(id).is_none());
                assert_eq!(data.get_temp::<usize>(unrelated_id), Some(7));
            });
        })
        .drop_without_applying_deltas();
    }

    #[test]
    fn lineage_home_column_spacing_uses_parent_viewport_without_phantom_scroll() {
        let (pitch, width) = lineage_column_spacing(2, 0.35, 1440.0);
        assert!(pitch > 1000.0);
        assert_eq!(width, 1440.0);
        assert_eq!(lineage_column_spacing(1, 1.0, 720.0).1, 720.0);
        let (pitch, width) = lineage_column_spacing(4, 1.0, 420.0);
        assert!(pitch >= 300.0 && width > 420.0);
    }

    #[test]
    fn pool_export_readiness_rejects_in_silico_selection_containers() {
        assert!(container_pool_export_readiness("Pool", 2, true).is_ok());
        assert!(container_pool_export_readiness("Singleton", 1, true).is_ok());
        assert_eq!(
            container_pool_export_readiness("Selection", 1, true),
            Err("Pool export requires a physical singleton or pool, not an in-silico selection")
        );
    }

    #[test]
    fn semantic_lineage_node_rect_is_clipped_to_visible_viewport() {
        let clip = egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(100.0, 100.0));
        let fully_visible =
            egui::Rect::from_min_max(egui::pos2(20.0, 30.0), egui::pos2(40.0, 50.0));
        assert_eq!(
            clipped_semantic_interaction_rect(fully_visible, clip),
            Some(fully_visible)
        );

        let partly_visible =
            egui::Rect::from_min_max(egui::pos2(90.0, 40.0), egui::pos2(120.0, 70.0));
        let clipped = clipped_semantic_interaction_rect(partly_visible, clip)
            .expect("partially visible node should remain semantically visible");
        assert_eq!(
            clipped,
            egui::Rect::from_min_max(egui::pos2(90.0, 40.0), egui::pos2(100.0, 70.0))
        );
        assert!(clip.contains(clipped.center()));
        assert!(partly_visible.contains(clipped.center()));

        let offscreen = egui::Rect::from_min_max(egui::pos2(120.0, 40.0), egui::pos2(150.0, 70.0));
        assert_eq!(clipped_semantic_interaction_rect(offscreen, clip), None);
    }
}
