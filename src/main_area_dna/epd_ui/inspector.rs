//! EPD tab in the transcript-start workspace. The two selectors are independent.

use super::*;

fn selectors(ui: &mut egui::Ui, request: &mut PromoterReferenceRequest) -> bool {
    let mut changed = false;
    let source = &request.source;
    ui.label(format!(
        "EPDnew / {} {} / {} / taxon {}",
        source.module, source.release, source.assembly, source.taxon_id
    ));
    ui.collapsing("Local input files", |ui| {
        for (role, file) in [
            ("BED", Some(&source.bed)),
            ("Symbols", source.symbols.as_ref()),
            ("Ensembl", source.ensembl.as_ref()),
        ] {
            if let Some(file) = file {
                ui.label(format!("{role}: {}", file.path));
                ui.small(format!(
                    "Expected SHA-256: {} | rows: {}",
                    file.expected_sha256.as_deref().unwrap_or("not pinned"),
                    file.expected_rows
                        .map_or_else(|| "not pinned".into(), |n| n.to_string())
                ));
            } else {
                ui.label(format!("{role}: not supplied"));
            }
        }
    });
    let Some(locus) = &mut request.locus else {
        return false;
    };
    ui.horizontal_wrapped(|ui| {
        let (kind, key) = match &mut request.query {
            PromoterReferenceQuery::PromoterId(key) => (0, key),
            PromoterReferenceQuery::GeneSymbol(key) => (1, key),
            PromoterReferenceQuery::EnsemblGeneId(key) => (2, key),
        };
        let mut next = kind;
        ui.label("EPD key");
        egui::ComboBox::from_id_salt("epd_key_kind").show_index(ui, &mut next, 3, |i| {
            ["Promoter ID", "Gene symbol", "Ensembl gene ID"][i]
        });
        changed |= ui
            .add(egui::TextEdit::singleline(key).desired_width(140.0))
            .changed();
        if kind != next {
            request.query = match next {
                0 => PromoterReferenceQuery::PromoterId(String::new()),
                1 => PromoterReferenceQuery::GeneSymbol(String::new()),
                _ => PromoterReferenceQuery::EnsemblGeneId(String::new()),
            };
            changed = true;
        }
        ui.label("Project gene").on_hover_text(
            "Gene name or ID used independently to inspect annotated starts on this locus.",
        );
        changed |= ui
            .add(egui::TextEdit::singleline(&mut locus.gene_query).desired_width(140.0))
            .changed();
    });
    ui.horizontal_wrapped(|ui| {
        if ui
            .button("Genome manifest...")
            .on_hover_text("Choose the prepared genome manifest for this locus.")
            .clicked()
            && let Some(path) = rfd::FileDialog::new()
                .add_filter("Prepared manifest", &["json"])
                .pick_file()
        {
            locus.prepared_manifest_path = path.into_os_string().into_string().unwrap_or_default();
            changed = true;
        }
        changed |= ui
            .add(egui::TextEdit::singleline(&mut locus.prepared_manifest_path).desired_width(330.0))
            .changed();
    });
    changed
}

fn source_details(ui: &mut egui::Ui, report: &PromoterReferenceReport) {
    ui.horizontal_wrapped(|ui| {
        ui.strong(match report.status {
            PromoterReferenceStatus::Matches => "Reference hits",
            PromoterReferenceStatus::NotListedInModule => "Not listed in this module",
            PromoterReferenceStatus::NoDirectMapping => "No direct mapping in this table",
            PromoterReferenceStatus::NotAssessable => "Lookup not assessable",
        });
        ui.label(format!(
            "{} | {}",
            report.hits.len(),
            if report.query_files_verified {
                "Query files verified"
            } else {
                "Unverified lookup only"
            }
        ));
    });
    if let Some(PromoterLocusComparison::Unavailable { detail, .. }) = &report.locus_comparison {
        ui.colored_label(
            ui.visuals().warn_fg_color,
            format!("No map comparison: {detail}"),
        );
    }
    ui.small(&report.non_claim);
    ui.collapsing(format!("Sources and checks | {} warnings", report.warnings.len()), |ui| {
        ui.label(format!("{}: {}", report.provider, report.source_url));
        for (role, file) in [("BED", &report.bed), ("Symbols", &report.symbols), ("Ensembl", &report.ensembl)] {
            ui.label(format!("{role}: {:?} | rows: {} | SHA-256: {}", file.status,
                file.rows.map_or_else(|| "not read".into(), |n| n.to_string()),
                file.sha256.as_deref().unwrap_or("not read")));
        }
        if let Some(PromoterLocusComparison::Evaluated { binding, inventory, .. }) = &report.locus_comparison {
            ui.label(format!("{} | {} | {}:{}-{} ({}) | {} = {}", binding.genome_id, binding.sequence_source,
                binding.chromosome, binding.start_1based, binding.end_1based, binding.anchor_strand, binding.epd_contig, binding.refseq_contig));
            ui.small(format!("Prepared sequence SHA-1: {}\nForward interval SHA-256: {}\nInventory source: {}", binding.prepared_sequence_sha1, binding.forward_interval_sha256, inventory.source_snapshot_sha256));
            ui.label(format!("{} annotated starts | {} transcripts excluded | {} unassigned", inventory.rows.len(), inventory.excluded_transcripts.len(), inventory.unassigned_transcripts.len()));
            for warning in &inventory.warnings { ui.label(warning); }
        }
        for warning in &report.warnings { ui.label(warning); }
    });
}

fn reference_status(row: Option<&PromoterLocusRow>) -> String {
    let Some(row) = row else {
        return "not compared".into();
    };
    match row.status {
        PromoterLocusStatus::OutsideLocus => "outside locus".into(),
        PromoterLocusStatus::DifferentContig => "different contig".into(),
        PromoterLocusStatus::NoExactStarts => "no exact annotated starts".into(),
        PromoterLocusStatus::NoSameStrandStart => "no start on this strand".into(),
        PromoterLocusStatus::Compared => {
            let mut offsets = row
                .offsets
                .iter()
                .take(3)
                .map(|offset| distance(offset.offset_bp))
                .collect::<Vec<_>>()
                .join(", ");
            if row.offsets.len() > 3 {
                offsets.push_str(&format!(" and {} more", row.offsets.len() - 3));
            }
            offsets
        }
    }
}

pub(super) fn distance(bp: i64) -> String {
    match bp.cmp(&0) {
        std::cmp::Ordering::Less => format!("{bp} bp upstream"),
        std::cmp::Ordering::Equal => "0 bp (same position)".into(),
        std::cmp::Ordering::Greater => format!("+{bp} bp downstream"),
    }
}

impl Comparison {
    pub(super) fn label(&self, target: Target) -> String {
        match target {
            Target::Reference(i) => {
                let hit = &self.report.hits[i];
                format!(
                    "EPD {} | {}:{} ({}) | {}{}",
                    hit.promoter_id,
                    hit.contig,
                    hit.tss_1based,
                    hit.strand,
                    reference_status(self.row(i)),
                    if hit.erratum_url.is_some() {
                        " | erratum"
                    } else {
                        ""
                    }
                )
            }
            Target::Annotation(i) => {
                let row = self.annotation(i).expect("inventory target");
                format!(
                    "{} | {}:{} ({}) | {} | {}",
                    row.annotation_source,
                    row.genomic_tss.reference.contig_name,
                    row.genomic_tss.start_0based + 1,
                    row.genomic_tss.strand.human_value(),
                    row.gene_label
                        .as_deref()
                        .or(row.gene_id.as_deref())
                        .unwrap_or("Annotation"),
                    row.tss_id
                )
            }
        }
    }

    pub(super) fn hover(&self, ui: &mut egui::Ui, target: Target) {
        ui.strong(self.label(target));
        if let Some(at) = self.position(target) {
            ui.label(format!("Local base {}", at + 1));
        }
        match target {
            Target::Reference(i) => {
                if let Some(row) = self.row(i) {
                    for offset in row.offsets.iter().take(4) {
                        ui.label(format!(
                            "{} vs. {} ({})",
                            distance(offset.offset_bp),
                            offset.annotated_tss_1based,
                            offset.tss_id
                        ));
                    }
                    if row.offsets.len() > 4 {
                        ui.label("More starts in EPD promoters...");
                    }
                }
            }
            Target::Annotation(i) => {
                if let Some(row) = self.annotation(i) {
                    ui.label(format!(
                        "{} transcript(s) | local strand {}",
                        row.transcript_ids.len(),
                        row.local_strand
                    ));
                }
            }
        }
    }

    fn details(&self, ui: &mut egui::Ui, target: Target) -> Option<Target> {
        let mut navigate = None;
        ui.separator();
        ui.strong(self.label(target));
        if let Some(at) = self.position(target)
            && ui
                .button(format!("Show local base {} on DNA map", at + 1))
                .clicked()
        {
            navigate = Some(target);
        }
        match target {
            Target::Annotation(i) => {
                if let Some(row) = self.annotation(i) {
                    ui.label(format!(
                        "{} | local strand {} | {}",
                        row.annotation_source,
                        row.local_strand,
                        row.transcript_ids.join(", ")
                    ));
                }
            }
            Target::Reference(i) => {
                let hit = &self.report.hits[i];
                ui.horizontal_wrapped(|ui| {
                    ui.label(format!("EPD symbol: {} | Ensembl: {}", hit.gene_symbol.as_deref().unwrap_or("not supplied"),
                        if hit.ensembl_gene_ids.is_empty() { "no direct link supplied".into() } else { hit.ensembl_gene_ids.join(", ") }));
                    if hit.promoter_id.bytes().all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b)) {
                        ui.hyperlink_to("EPD online", format!("https://epd.expasy.org/cgi-bin/epd/get_doc?db=hgEpdNew&format=genome&entry={}", hit.promoter_id))
                            .on_hover_text("Opens this ID in your browser. The current website may differ from the local release.");
                    }
                    if let Some(url) = &hit.erratum_url { ui.hyperlink_to("Source erratum", url); }
                });
                if let Some(row) = self.row(i).filter(|r| !r.offsets.is_empty()) {
                    ui.small("EPD relative to each annotated start in transcription direction. Equal positions do not establish transcript identity.");
                    let height = ui
                        .spacing()
                        .interact_size
                        .y
                        .max(ui.text_style_height(&egui::TextStyle::Body));
                    egui::ScrollArea::vertical()
                        .id_salt(("epd_offsets", i))
                        .max_height(180.0)
                        .show_rows(ui, height, row.offsets.len(), |ui, range| {
                            for offset in &row.offsets[range] {
                                let index = self.by_id[&offset.tss_id];
                                let annotation = self.annotation(index).expect("verified offset");
                                ui.horizontal(|ui| {
                                    if ui
                                        .button(format!(
                                            "Show DNA {}",
                                            annotation.tss_local_0based + 1
                                        ))
                                        .clicked()
                                    {
                                        navigate = Some(Target::Annotation(index));
                                    }
                                    ui.strong(distance(offset.offset_bp));
                                    let evidence = format!(
                                        "{} | genomic {} | {} | {}",
                                        annotation.annotation_source,
                                        offset.annotated_tss_1based,
                                        offset.tss_id,
                                        annotation.transcript_ids.join(", ")
                                    );
                                    ui.add(egui::Label::new(&evidence).truncate())
                                        .on_hover_text(evidence);
                                });
                            }
                        });
                }
            }
        }
        navigate
    }
}

impl MainAreaDna {
    pub(in crate::main_area_dna) fn render_epd_inspector(&mut self, ui: &mut egui::Ui) -> bool {
        let mut navigate = None;
        egui::ScrollArea::vertical().id_salt("epd_inspector").show(ui, |ui| {
            ui.small("Compare EPDnew starts with a project gene on a verified linear locus. Local files only; use absolute paths or paths relative to GENtle's working directory.");
            let busy = self.epd_ui.pending.is_some();
            ui.horizontal_wrapped(|ui| {
                if ui.add_enabled(!busy, egui::Button::new("Load request JSON..."))
                    .on_hover_text("Use the input to promoters reference-inspect (source, query, optional locus). No files listed in it are inspected until Compare.")
                    .clicked()
                    && let Some(path) = rfd::FileDialog::new().add_filter("EPD request", &["json"]).pick_file()
                {
                    self.start_epd(Job::Load(path), ui.ctx());
                }
                if busy {
                    ui.spinner();
                    if ui.button("Stop waiting").on_hover_text("Ignore the private worker result. File reading may finish in the background.").clicked() {
                        self.epd_ui.invalidate("Stopped waiting; late results will be ignored.");
                    }
                } else if self.epd_ui.draft.is_some() && ui.button("Clear").clicked() {
                    self.epd_ui.draft = None;
                    self.epd_ui.invalidate("");
                }
            });
            ui.add_enabled_ui(self.epd_ui.pending.is_none(), |ui| {
                if let Some(request) = self.epd_ui.draft.as_mut() {
                    let changed = selectors(ui, request);
                    let ready = request.locus.as_ref().is_some_and(|locus| {
                        !locus.gene_query.trim().is_empty() && !locus.prepared_manifest_path.trim().is_empty()
                    });
                    if ui.add_enabled(ready, egui::Button::new("Compare with annotated starts"))
                        .on_disabled_hover_text("Specify the project gene and a prepared genome manifest.")
                        .clicked() {
                        let job = Job::Compare(request.clone());
                        self.start_epd(job, ui.ctx());
                    } else if changed {
                        self.epd_ui.invalidate("Inputs changed. Compare again.");
                    }
                }
            });
            if !self.epd_ui.message.is_empty() { ui.label(&self.epd_ui.message); }
            let Some(result) = self.current_epd() else { return };
            source_details(ui, &result.report);
            let rect = ui.available_rect_before_wrap();
            navigate = self.paint_epd_lanes(ui, &result, rect.left() + 8.0, rect.right() - 8.0, true);
            if navigate.is_some() { return; }
            let state = &mut self.epd_ui;
            if !result.references.is_empty() || !result.annotations.is_empty() {
                ui.checkbox(&mut state.hide_tracks, "Hide EPD and annotation tracks on maps");
            }
            let hits = result.report.hits.len();
            if hits == 0 { return; }
            if !state.cluster.is_empty() {
                ui.horizontal_wrapped(|ui| {
                    ui.label("Several starts share this marker. Choose one:");
                    if ui.button("Show all starts").clicked() { state.cluster.clear(); }
                });
            } else {
                ui.small("Select a start for its evidence and DNA links. Coordinates are 1-based.");
            }
            let clustered = !state.cluster.is_empty();
            let count = if clustered { state.cluster.len() } else { hits + result.annotations.len() };
            let height = ui.spacing().interact_size.y.max(ui.text_style_height(&egui::TextStyle::Body));
            egui::ScrollArea::vertical().id_salt(("epd_starts", clustered))
                .max_height(155.0).show_rows(ui, height, count, |ui, range| {
                    for index in range {
                        let target = if clustered { state.cluster[index] } else if index < hits {
                            Target::Reference(index)
                        } else { result.annotations[index - hits].1 };
                        let button = egui::Button::selectable(state.selected == Some(target), result.label(target)).truncate();
                        if ui.add_sized([ui.available_width(), height], button)
                            .on_hover_ui(|ui| result.hover(ui, target)).clicked()
                        {
                            state.selected = Some(target);
                        }
                    }
                });
            if let Some(selected) = state.selected {
                navigate = result.details(ui, selected);
            }
        });
        navigate.is_some_and(|target| self.focus_epd(target))
    }
}
