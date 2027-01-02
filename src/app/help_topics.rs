//! Stable, presentation-only window help destinations. Manual navigation never
//! captures a window, sends an agent request, or changes the engine project.

use eframe::egui;

macro_rules! help_topics {
    ($($name:ident => ($topic:literal, $fragment:literal)),+ $(,)?) => {
        #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
        pub(crate) enum HelpTopic { $($name),+ }

        impl HelpTopic {
            pub(super) fn destination(self) -> (&'static str, &'static str) {
                match self { $(Self::$name => ($topic, $fragment)),+ }
            }

            #[cfg(test)]
            pub(super) const ALL: &[Self] = &[$(Self::$name),+];
        }
    };
}

help_topics! {
    MainWindow => ("main-window-layout", ""),
    BenchCalculator => ("main-window-layout", "bench-calculator"),
    ProjectSearch => ("command-palette-and-historyjobs-panels", "search-loaded-project"),
    RenameProject => ("project-overview-and-collections", "rename-project"),
    EditLeaf => ("lineage-node-actions", "rename-or-remove-a-leaf"),
    UnsavedChanges => ("project-overview-and-collections", "unsaved-changes"),
    DnaViewer => ("dna-window-panels", ""),
    SequenceTools => ("dna-window-panels", "sequence-tools"),
    OperationFailed => ("dna-window-panels", "operation-failed"),
    FeatureEditor => ("feature-tree-and-selection", "feature-editor"),
    CatalogAnnotations => ("feature-tree-and-selection", "suggest-catalog-annotations"),
    PresentationExport => ("toolbar-buttons", "circular-map-presentation-export"),
    MapComparison => ("map-interactions", "compare-spans-on-two-dna-maps"),
    SavedRegions => ("saved-genomic-regions", ""),
    Conservation => ("conservation-workspace", ""),
    TataBox => ("tata-box-evidence-in-the-dna-viewer", ""),
    TranscriptStarts => ("tss--regulatory-dna-display", "transcript-starts"),
    PromoterCofactors => ("promoter-cofactors", ""),
    Configuration => ("configuration-window", ""),
    Help => ("help-manuals", ""),
    About => ("about-gentle", ""),
    CommandPalette => ("command-palette-and-historyjobs-panels", ""),
    History => ("status-history-and-background-jobs", "operation-history"),
    Jobs => ("status-history-and-background-jobs", "background-jobs"),
    GenomePrepare => ("reference-genomes-main-menu", "prepare-reference-or-helper-genome"),
    GenomeRetrieve => ("reference-genomes-main-menu", "retrieve-genomic-or-helper-sequence"),
    GenomeBlast => ("reference-genomes-main-menu", "blast-genome-or-helper-sequence"),
    GenomeInspector => ("reference-genomes-main-menu", "prepared-references"),
    GenomeTracks => ("reference-genomes-main-menu", "import-genome-tracks"),
    GenomeCaches => ("reference-genomes-main-menu", "clear-caches"),
    GenomeReindex => ("reference-genomes-main-menu", "reindex-prepared-genome"),
    GenomeChoice => ("reference-genomes-main-menu", "select-prepared-genome"),
    GenomeRemoval => ("reference-genomes-main-menu", "remove-prepared-genome"),
    CatalogRemoval => ("reference-genomes-main-menu", "remove-catalog-entry"),
    EnsemblUpdate => ("reference-genomes-main-menu", "update-ensembl-specs"),
    EnsemblBrowse => ("reference-genomes-main-menu", "browse-ensembl-candidates"),
    EnsemblInstall => ("reference-genomes-main-menu", "quick-install-ensembl-candidate"),
    DesiredConstruct => ("desired-construct-cartoon", ""),
    Gibson => ("gibson-workspace", "plan-a-gibson-assembly"),
    GibsonComparison => ("gibson-workspace", "fragment-origins-on-the-product-map"),
    TwoFragments => ("gibson-workspace", "review-two-fragments"),
    DuplexResection => ("duplex-resection-preview", ""),
    Mutagenesis => ("quikchange-mutagenesis-workspace", ""),
    MolecularWorkflow => ("primer-qpcr-and-sequence-specific-rt-design", "molecular-workflow"),
    PrimerInventory => ("toolbar-buttons", "primer-inventory"),
    PrimerLibrary => ("toolbar-buttons", "primer-library"),
    ProductPrimerPair => ("gibson-workspace", "check-an-existing-primer-pair-on-the-product"),
    Rack => ("rack-view", ""),
    RackPlacement => ("rack-view", "place-an-arrangement"),
    RackLabels => ("rack-view", "preview-rack-labels"),
    SerialGel => ("serial-gel-ladder-view", "pool-and-arrangement-gels"),
    GelImage => ("measured-gel-images-11-development", ""),
    PcrDesign => ("primer-qpcr-and-sequence-specific-rt-design", ""),
    SequencingConfirmation => ("sequencing-confirmation", ""),
    Planning => ("experiment-planning", ""),
    RoutineAssistant => ("routine-assistant", ""),
    AgentAssistant => ("agent-assistant", ""),
    ExternalServices => ("external-services-window", ""),
    GeneSets => ("gene-set-inspector-and-collection-operations", ""),
    EvidencePreparation => ("array-tracks-in-dna-viewer", ""),
    MicroRna => ("microrna-target-scan", ""),
    Nanostructure => ("dna-nanostructure-inspector", ""),
    ClawBio => ("gentle-shell-gui", "clawbio-window"),
    NewSequence => ("loading-and-creating-sequences", ""),
    SequencePreview => ("loading-and-creating-sequences", "preview-a-sequence-file"),
    Genbank => ("loading-and-creating-sequences", "genbank-and-dbsnp-fetch"),
    ProteinEvidence => ("loading-and-creating-sequences", "protein-evidence-window"),
    Jaspar => ("loading-and-creating-sequences", "jaspar-expert-window"),
    ProteinExpression => ("protein-expression-handoff", ""),
    RnaPanel => ("rna-read-panel", ""),
    Dotplot => ("map-modes-and-dotplot-workspace", ""),
    Splicing => ("splicing-expert-workspace", ""),
    RnaReads => ("rna-read-mapping-workspace", ""),
    PromoterDesign => ("loading-and-creating-sequences", "promoter-design-window"),
    Isoforms => ("isoform-architecture-panels-engine-ops", ""),
    ProteinExpert => ("isoform-architecture-panels-engine-ops", "protein-expert"),
}

fn request_id() -> egui::Id {
    egui::Id::unique("gentle.manual_help_request")
}

pub(crate) fn request(ctx: &egui::Context, topic: HelpTopic) {
    ctx.data_mut(|data| data.insert_temp(request_id(), topic));
    ctx.request_repaint_of(egui::ViewportId::ROOT);
}

pub(super) fn take_request(ctx: &egui::Context) -> Option<HelpTopic> {
    ctx.data_mut(|data| {
        let topic = data.get_temp::<HelpTopic>(request_id());
        data.remove::<HelpTopic>(request_id());
        topic
    })
}

// A viewport can contain several hosted windows, including child dialogs that
// have no independent native menu entry. Only keep layers drawn in this pass.
#[derive(Clone, Default)]
struct WindowHelp {
    layers: Vec<(egui::LayerId, HelpTopic)>,
    front: Option<HelpTopic>,
    foreground_dialog: bool,
}

fn window_help_id(viewport: egui::ViewportId) -> egui::Id {
    egui::Id::unique(("gentle.window_help", viewport))
}

pub(super) fn visible_topic(ctx: &egui::Context, viewport: egui::ViewportId) -> Option<HelpTopic> {
    ctx.data(|data| data.get_temp::<WindowHelp>(window_help_id(viewport))?.front)
}

pub(super) fn has_foreground_dialog(ctx: &egui::Context) -> bool {
    let id = window_help_id(ctx.viewport_id());
    ctx.data(|data| data.get_temp::<WindowHelp>(id).is_some_and(|w| w.foreground_dialog))
}

fn finish_window_help(ctx: &egui::Context) {
    let id = window_help_id(ctx.viewport_id());
    let front = ctx.memory_mut(|memory| {
        let mut windows = memory.data.remove_temp::<WindowHelp>(id)?;
        // Layer order is back to front, not the order of the render calls.
        windows.front = memory
            .layer_ids()
            .filter_map(|layer| windows.layers.iter().find(|(id, _)| *id == layer))
            .max_by_key(|(layer, _)| layer.order)
            .or_else(|| windows.layers.iter().max_by_key(|(layer, _)| layer.order))
            .map(|(_, topic)| *topic);
        windows.foreground_dialog = windows.layers.iter().any(|(layer, topic)| {
            layer.order == egui::Order::Foreground && *topic != HelpTopic::Help
        });
        windows.layers.clear();
        let topic = windows.front;
        memory.data.insert_temp(id, windows);
        topic
    });
    if let Some(topic) = front
        && ctx.input_mut(|input| {
            use egui::{Key, KeyboardShortcut, Modifiers};
            input.consume_shortcut(&KeyboardShortcut::new(Modifiers::NONE, Key::F1))
                || input.consume_shortcut(&KeyboardShortcut::new(Modifiers::CTRL, Key::F1))
                || input.consume_shortcut(&KeyboardShortcut::new(
                    Modifiers::COMMAND | Modifiers::SHIFT,
                    Key::Slash,
                ))
        })
    {
        request(ctx, topic);
    }
}

pub(super) fn install_window_help(ctx: &egui::Context) {
    ctx.on_end_pass(
        "GENtle window help",
        std::sync::Arc::new(|ui| finish_window_help(ui.ctx())),
    );
}

pub(crate) fn button(ui: &mut egui::Ui, topic: HelpTopic) -> egui::Response {
    let id = window_help_id(ui.ctx().viewport_id());
    let layer = ui.layer_id();
    ui.ctx().data_mut(|data| {
        data.get_temp_mut_or_default::<WindowHelp>(id)
            .layers
            .push((layer, topic));
    });
    let response = ui.button(crate::i18n::tr("button.help"));
    if response.clicked() {
        request(ui.ctx(), topic);
    }
    response
}
