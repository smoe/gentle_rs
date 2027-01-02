//! Open-window registry and deferred child-window placement helpers.
//!
//! This submodule keeps the application-wide window listing/focus plumbing in
//! one place so the main app file can focus more on menu/dialog orchestration.

use super::*;
use crate::engine_shell::UiIntentTarget;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GuiProminentGlossaryEntry {
    pub glossary_path: &'static str,
    pub menu_path: &'static str,
    pub palette_title: &'static str,
    pub ui_intent_target: Option<UiIntentTarget>,
}

const GUI_PROMINENT_GLOSSARY_ENTRIES: &[GuiProminentGlossaryEntry] = &[
    GuiProminentGlossaryEntry {
        glossary_path: "rna-reads panel-demo",
        menu_path: "Genome > RNA Read Panel... > Prepare synthetic rehearsal...",
        palette_title: "RNA Read Panel",
        ui_intent_target: Some(UiIntentTarget::RnaReadPanel),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "rna-reads panel-screen",
        menu_path: "Genome > RNA Read Panel... > Screen > Run reviewed screen",
        palette_title: "RNA Read Panel",
        ui_intent_target: Some(UiIntentTarget::RnaReadPanel),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "rna-reads panel-show",
        menu_path: "Genome > RNA Read Panel... > Inspect",
        palette_title: "RNA Read Panel",
        ui_intent_target: Some(UiIntentTarget::RnaReadPanel),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "rna-reads panel-cancel",
        menu_path: "Genome > RNA Read Panel... > Runs > Request cancellation",
        palette_title: "RNA Read Panel",
        ui_intent_target: Some(UiIntentTarget::RnaReadPanel),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "rna-reads panel-export-summary",
        menu_path: "Genome > RNA Read Panel... > Export > Export reviewed summary",
        palette_title: "RNA Read Panel",
        ui_intent_target: Some(UiIntentTarget::RnaReadPanel),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "rna-reads panel-build",
        menu_path: "Genome > RNA Read Panel...",
        palette_title: "RNA Read Panel",
        ui_intent_target: Some(UiIntentTarget::RnaReadPanel),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "planning protein-expression-handoff",
        menu_path: "Services > Protein Expression Handoff...",
        palette_title: "Protein Expression Handoff",
        ui_intent_target: Some(UiIntentTarget::ProteinExpressionHandoff),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "promoters reference-inspect",
        menu_path: "DNA Sequence Viewer > TFBS scan > EPD promoters...",
        palette_title: "Transcript Starts / TSS Windows",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "promoters reference-export",
        menu_path: "DNA Sequence Viewer > TFBS scan > EPD promoters... > Export",
        palette_title: "Transcript Starts / TSS Windows",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "promoters reference-materialize",
        menu_path: "DNA Sequence Viewer > TFBS scan > EPD promoters... > Add reviewed markers",
        palette_title: "Transcript Starts / TSS Windows",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "promoters tss-collection",
        menu_path: "Transcript starts > Inspect stored collection",
        palette_title: "Transcript Starts / TSS Windows",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "promoters tss-forget",
        menu_path: "Transcript starts > Forget registry entry... > Confirm forget registry entry",
        palette_title: "Transcript Starts / TSS Windows",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "promoters tss-list",
        menu_path: "Transcript starts > Refresh collections",
        palette_title: "Transcript Starts / TSS Windows",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "promoters tss-inventory",
        menu_path: "DNA Sequence Viewer > TFBS scan > Transcript starts / TSS windows...",
        palette_title: "Transcript Starts / TSS Windows",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "promoters tss-materialize",
        menu_path: "Transcript starts > Approve and create selected windows",
        palette_title: "Transcript Starts / TSS Windows",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "promoters tata-screen",
        menu_path: "DNA Sequence Viewer > TFBS scan > TATA-box evidence",
        palette_title: "TATA-box Evidence",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "promoters tata-materialize",
        menu_path: "TATA-box evidence > Add selected to DNA map",
        palette_title: "TATA-box Evidence",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "load-project",
        menu_path: "File > Open Project...",
        palette_title: "Open Project",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "save-project",
        menu_path: "File > Save Project...",
        palette_title: "Save Project",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "sequence-file preview",
        menu_path: "File > Preview Sequence File...",
        palette_title: "Preview Sequence File",
        ui_intent_target: Some(UiIntentTarget::SequencePreview),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "sequence-file export",
        menu_path: "File > Preview Sequence File... > Export selected record",
        palette_title: "Preview Sequence File",
        ui_intent_target: Some(UiIntentTarget::SequencePreview),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "history undo",
        menu_path: "Edit > Undo",
        palette_title: "Undo Last Operation",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "history redo",
        menu_path: "Edit > Redo",
        palette_title: "Redo Last Operation",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "gibson preview",
        menu_path: "Patterns > Gibson...",
        palette_title: "Gibson",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "gibson apply",
        menu_path: "Patterns > Gibson...",
        palette_title: "Gibson",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "genomes prepare",
        menu_path: "Genome > Prepare Reference Genome...",
        palette_title: "Prepare Reference Genome",
        ui_intent_target: Some(UiIntentTarget::PrepareReferenceGenome),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "genomes extract-region",
        menu_path: "Genome > Retrieve Genomic Sequence...",
        palette_title: "Retrieve Genomic Sequence",
        ui_intent_target: Some(UiIntentTarget::RetrieveGenomeSequence),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "genomes extract-gene",
        menu_path: "Genome > Retrieve Genomic Sequence...",
        palette_title: "Retrieve Genomic Sequence",
        ui_intent_target: Some(UiIntentTarget::RetrieveGenomeSequence),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "genomes blast-track",
        menu_path: "Genome > BLAST Genome Sequence...",
        palette_title: "BLAST Genome Sequence",
        ui_intent_target: Some(UiIntentTarget::BlastGenomeSequence),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "helpers prepare",
        menu_path: "Genome > Prepare Helper Genome...",
        palette_title: "Prepare Helper Genome",
        ui_intent_target: Some(UiIntentTarget::PrepareHelperGenome),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "helpers extract-region",
        menu_path: "Genome > Retrieve Helper Sequence...",
        palette_title: "Retrieve Helper Sequence",
        ui_intent_target: Some(UiIntentTarget::RetrieveHelperSequence),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "helpers extract-gene",
        menu_path: "Genome > Retrieve Helper Sequence...",
        palette_title: "Retrieve Helper Sequence",
        ui_intent_target: Some(UiIntentTarget::RetrieveHelperSequence),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "helpers blast-track",
        menu_path: "Genome > BLAST Helper Sequence...",
        palette_title: "BLAST Helper Sequence",
        ui_intent_target: Some(UiIntentTarget::BlastHelperSequence),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "tracks import-bed",
        menu_path: "Genome > Import Genome Track...",
        palette_title: "Import Genome Track",
        ui_intent_target: Some(UiIntentTarget::ImportGenomeTrack),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "tracks import-bigwig",
        menu_path: "Genome > Import Genome Track...",
        palette_title: "Import Genome Track",
        ui_intent_target: Some(UiIntentTarget::ImportGenomeTrack),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "tracks import-vcf",
        menu_path: "Genome > Import Genome Track...",
        palette_title: "Import Genome Track",
        ui_intent_target: Some(UiIntentTarget::ImportGenomeTrack),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "features edit-location",
        menu_path: "Edit > Feature Location Editor...",
        palette_title: "Feature Location Editor",
        ui_intent_target: Some(UiIntentTarget::FeatureLocationEditor),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "features create",
        menu_path: "Edit > Feature Location Editor...",
        palette_title: "Feature Location Editor",
        ui_intent_target: Some(UiIntentTarget::FeatureLocationEditor),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "features delete",
        menu_path: "Edit > Feature Location Editor...",
        palette_title: "Feature Location Editor",
        ui_intent_target: Some(UiIntentTarget::FeatureLocationEditor),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "features split",
        menu_path: "Edit > Feature Location Editor...",
        palette_title: "Feature Location Editor",
        ui_intent_target: Some(UiIntentTarget::FeatureLocationEditor),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "features merge",
        menu_path: "Edit > Feature Location Editor...",
        palette_title: "Feature Location Editor",
        ui_intent_target: Some(UiIntentTarget::FeatureLocationEditor),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "primers design",
        menu_path: "Patterns > PCR Designer...",
        palette_title: "PCR Designer",
        ui_intent_target: Some(UiIntentTarget::PcrDesign),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "primers design-qpcr",
        menu_path: "Patterns > PCR Designer...",
        palette_title: "PCR Designer",
        ui_intent_target: Some(UiIntentTarget::PcrDesign),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "primers design-transcript-assay-panel",
        menu_path: "Patterns > PCR Designer...",
        palette_title: "PCR Designer",
        ui_intent_target: Some(UiIntentTarget::PcrDesign),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "primers experimental-handoff",
        menu_path: "Patterns > PCR Designer...",
        palette_title: "PCR Designer",
        ui_intent_target: Some(UiIntentTarget::PcrDesign),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "seq-confirm run",
        menu_path: "Patterns > Sequencing Confirmation...",
        palette_title: "Sequencing Confirmation",
        ui_intent_target: Some(UiIntentTarget::SequencingConfirmation),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "gene-sets resolve",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "gene-sets check-background",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "gene-sets compare-groups",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "gene-sets gene-heatmap",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "gene-sets probe-transcripts",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "gene-sets heatmap",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "gene-sets create-pool",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "gene-sets regulatory-partner-screen",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "collections run primer-specificity",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "collections run restriction-scan",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "collections run tfbs-scan",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "features genomic-motif-evidence",
        menu_path: "DNA Sequence Viewer > TFBS scan > Precomputed hits",
        palette_title: "Precomputed Genomic Motif Evidence",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "features promoter-cofactors",
        menu_path: "File > Promoter Cofactors...",
        palette_title: "Promoter Cofactors",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "regions preview-feature",
        menu_path: "File > Promoter Cofactors... > Saved motif: DNA annotation",
        palette_title: "Promoter Cofactors",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "regions materialize-feature",
        menu_path: "File > Promoter Cofactors... > Saved motif: DNA annotation",
        palette_title: "Promoter Cofactors",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "regions create",
        menu_path: "Genome > Saved Genomic Regions...",
        palette_title: "Saved Genomic Regions",
        ui_intent_target: Some(UiIntentTarget::SavedGenomicRegions),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "regions capture",
        menu_path: "Genome > Saved Genomic Regions...",
        palette_title: "Saved Genomic Regions",
        ui_intent_target: Some(UiIntentTarget::SavedGenomicRegions),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "regions list",
        menu_path: "Genome > Saved Genomic Regions...",
        palette_title: "Saved Genomic Regions",
        ui_intent_target: Some(UiIntentTarget::SavedGenomicRegions),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "regions update",
        menu_path: "Genome > Saved Genomic Regions...",
        palette_title: "Saved Genomic Regions",
        ui_intent_target: Some(UiIntentTarget::SavedGenomicRegions),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "regions import",
        menu_path: "Genome > Saved Genomic Regions...",
        palette_title: "Saved Genomic Regions",
        ui_intent_target: Some(UiIntentTarget::SavedGenomicRegions),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "regions export",
        menu_path: "Genome > Saved Genomic Regions...",
        palette_title: "Saved Genomic Regions",
        ui_intent_target: Some(UiIntentTarget::SavedGenomicRegions),
    },
    GuiProminentGlossaryEntry {
        glossary_path: "regions homology-screen",
        menu_path: "DNA Sequence Viewer > Saved genomic regions > Conservation...",
        palette_title: "Genomic Region Conservation",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "regions render-homology-svg",
        menu_path: "Conservation > Export SVG...",
        palette_title: "Genomic Region Conservation",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "promoters assess-conserved-modules",
        menu_path: "Conservation > Assess selected evidence",
        palette_title: "Genomic Region Conservation",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "collections run digest",
        menu_path: "Genome > Gene Set Inspector...",
        palette_title: "Gene Set Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "collections run export-pool",
        menu_path: "Project Overview > Containers",
        palette_title: "Project Overview",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "mirna scan-target",
        menu_path: "Patterns > microRNA Target Scan...",
        palette_title: "microRNA Target Scan",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "nanostructures inspect",
        menu_path: "Patterns > DNA Nanostructure Inspector...",
        palette_title: "DNA Nanostructure Inspector",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "duplex resection-preview",
        menu_path: "Patterns > 5′-End Resection Preview...",
        palette_title: "5′-End Resection Preview",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "splicing cryptic-screen",
        menu_path: "DNA Sequence Viewer > Sequence Tools > Cryptic-splicing structural screen",
        palette_title: "Cryptic-splicing Structural Screen",
        ui_intent_target: None,
    },
    GuiProminentGlossaryEntry {
        glossary_path: "splicing cryptic-render",
        menu_path: "Splicing Expert > Cryptic screen > Render SVG",
        palette_title: "Cryptic-splicing Structural Screen",
        ui_intent_target: None,
    },
];

pub fn gui_prominent_glossary_entries() -> &'static [GuiProminentGlossaryEntry] {
    GUI_PROMINENT_GLOSSARY_ENTRIES
}

#[derive(Clone, Debug)]
pub(super) struct OpenWindowEntry {
    pub(super) help_topic: HelpTopic,
    pub(super) native_menu_key: u64,
    pub(super) viewport_id: ViewportId,
    pub(super) title: String,
    pub(super) detail: String,
}

#[derive(PartialEq, Eq)]
enum ToolHost {
    Hosted,
    Modal,
    Detachable,
}

struct ToolWindow {
    entry: OpenWindowEntry,
    layer: egui::LayerId,
    host: ToolHost,
}

impl GENtleApp {
    // Use the same visibility predicate for cache invalidation and menu membership.
    fn open_tool_topics(&self) -> impl Iterator<Item = HelpTopic> {
        [
            (self.show_about_dialog || self.show_about_details_dialog, HelpTopic::About),
            (self.show_cache_cleanup_dialog, HelpTopic::GenomeCaches),
            (self.show_reference_genome_inspector_dialog, HelpTopic::GenomeInspector),
            (self.bench_calculator.open, HelpTopic::BenchCalculator),
            (self.desired_construct_ui.open, HelpTopic::DesiredConstruct),
            (self.molecular_navigation.show, HelpTopic::MolecularWorkflow),
            (self.cofactor_browser.open, HelpTopic::PromoterCofactors),
            (self.clawbio_panel.show_panel, HelpTopic::ClawBio),
            (self.mirna_panel.show_panel, HelpTopic::MicroRna),
            (self.site_directed_mutagenesis_ui.open, HelpTopic::Mutagenesis),
            (self.project_search_ui.open, HelpTopic::ProjectSearch),
            (self.show_rack_dialog, HelpTopic::Rack),
            (self.show_rack_labels_preview_dialog, HelpTopic::RackLabels),
        ]
        .into_iter()
        .filter_map(|(open, topic)| open.then_some(topic))
    }

    fn registered_tools(&self) -> impl Iterator<Item = ToolWindow> + '_ {
        self.open_tool_topics().map(|help_topic| {
            let helper = matches!(self.genome_dialog_scope, GenomeDialogScope::Helper);
            // Hosted-only tools need a menu key, but never receive native viewport commands.
            let viewport_id = match help_topic {
                HelpTopic::PromoterCofactors => ViewportId::from_hash_of("promoter_cofactor_browser"),
                HelpTopic::ClawBio => Self::clawbio_viewport_id(),
                HelpTopic::MicroRna => Self::mirna_target_scan_viewport_id(),
                HelpTopic::Mutagenesis => Self::site_directed_mutagenesis_viewport_id(),
                HelpTopic::ProjectSearch => Self::project_search_viewport_id(),
                HelpTopic::Rack => Self::rack_viewport_id(),
                HelpTopic::RackLabels => Self::rack_labels_preview_viewport_id(),
                _ => ViewportId::from_hash_of(("hosted_tool", help_topic)),
            };
            let (window_id, title, detail, host) = match help_topic {
                HelpTopic::About => (
                    egui::Id::unique(if self.show_about_details_dialog {
                        "about_gentle_details_modal"
                    } else {
                        "about_gentle_modal"
                    }),
                    self.tr(if self.show_about_details_dialog {
                        "about.details.title"
                    } else {
                        "about.title"
                    }),
                    "Application information",
                    ToolHost::Modal,
                ),
                HelpTopic::GenomeCaches => (
                    egui::Id::unique("clear_caches_modal"),
                    "Clear Caches".to_owned(),
                    "Review local caches",
                    ToolHost::Modal,
                ),
                HelpTopic::GenomeInspector => (
                    egui::Id::unique(("hosted_reference_genome_inspector_window", helper)),
                    if helper {
                        "Prepared Helper Genomes"
                    } else {
                        "Prepared Genome References"
                    }
                    .to_owned(),
                    "Inspect prepared genomes",
                    ToolHost::Hosted,
                ),
                HelpTopic::BenchCalculator => (
                    egui::Id::unique("bench_calculator"),
                    "Bench calculator".to_owned(),
                    "Laboratory calculations",
                    ToolHost::Hosted,
                ),
                HelpTopic::DesiredConstruct => (
                    egui::Id::unique("desired_construct_cartoon_window"),
                    "Desired Construct Cartoon".to_owned(),
                    "Inspect construct components",
                    ToolHost::Hosted,
                ),
                HelpTopic::MolecularWorkflow => (
                    egui::Id::unique("hosted_molecular_navigation_window"),
                    "Molecular Workflow".to_owned(),
                    "Navigate operations and products",
                    ToolHost::Hosted,
                ),
                HelpTopic::PromoterCofactors => (
                    egui::Id::unique("promoter_cofactors"),
                    "Promoter Cofactors".to_owned(),
                    "Browse candidate cofactors",
                    ToolHost::Hosted,
                ),
                HelpTopic::ClawBio => (
                    Self::hosted_clawbio_window_id(),
                    "ClawBio".to_owned(),
                    "External workflows",
                    ToolHost::Hosted,
                ),
                HelpTopic::MicroRna => (
                    Self::hosted_mirna_target_scan_window_id(),
                    "microRNA Target Scan".to_owned(),
                    "Review target candidates",
                    ToolHost::Hosted,
                ),
                HelpTopic::Mutagenesis => (
                    egui::Id::unique(("hosted_site_directed_mutagenesis_window", viewport_id)),
                    "QuikChange-style plasmid mutagenesis".to_owned(),
                    "Design mutagenic primers",
                    ToolHost::Detachable,
                ),
                HelpTopic::ProjectSearch => (
                    egui::Id::unique("project_search"),
                    self.tr("menu.edit.project_search").trim_end_matches('.').to_owned(),
                    "Search loaded sequences",
                    ToolHost::Detachable,
                ),
                HelpTopic::Rack => (
                    egui::Id::unique(("hosted_rack_window", viewport_id)),
                    self.rack_window_title(),
                    "Physical rack layout",
                    ToolHost::Detachable,
                ),
                HelpTopic::RackLabels => (
                    egui::Id::unique(("hosted_rack_labels_preview_window", viewport_id)),
                    self.rack_labels_preview_title(),
                    "Review printable labels",
                    ToolHost::Detachable,
                ),
                _ => unreachable!("only open_tool_topics are registered here"),
            };
            let order = if host == ToolHost::Modal {
                egui::Order::Foreground
            } else {
                egui::Order::Middle
            };
            ToolWindow {
                entry: OpenWindowEntry {
                    native_menu_key: Self::native_menu_key_for_viewport(viewport_id),
                    viewport_id,
                    help_topic,
                    title,
                    detail: detail.to_owned(),
                },
                layer: egui::LayerId::new(order, window_id),
                host,
            }
        })
    }

    fn embedded_window_layer_from_window_id(window_id: egui::Id) -> egui::LayerId {
        egui::LayerId::new(egui::Order::Middle, window_id)
    }

    fn embedded_window_layer_from_title(title: impl Into<String>) -> egui::LayerId {
        Self::embedded_window_layer_from_window_id(egui::Id::unique(title.into()))
    }

    pub(crate) fn embedded_window_layer_id_for_viewport(
        &self,
        viewport_id: ViewportId,
    ) -> Option<egui::LayerId> {
        if viewport_id == ViewportId::ROOT {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::main_workspace_hosted_window_id(),
            ));
        }
        if viewport_id == Self::configuration_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::hosted_configuration_window_id(),
            ));
        }
        if viewport_id == Self::help_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::hosted_help_window_id(),
            ));
        }
        if viewport_id == Self::command_palette_viewport_id() {
            return Some(Self::embedded_window_layer_from_title("Command Palette"));
        }
        if viewport_id == Self::sequence_preview_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::hosted_sequence_preview_id(),
            ));
        }
        if viewport_id == Self::protein_expression_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::hosted_protein_expression_window_id(),
            ));
        }
        if viewport_id == Self::rna_panel_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::hosted_rna_panel_window_id(),
            ));
        }
        if viewport_id == Self::external_services_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::hosted_external_services_window_id(),
            ));
        }
        if viewport_id == Self::gene_set_inspector_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::hosted_gene_set_inspector_window_id(),
            ));
        }
        if viewport_id == Self::nanostructure_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::hosted_nanostructure_window_id(),
            ));
        }
        if viewport_id == Self::duplex_resection_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::hosted_duplex_resection_window_id(),
            ));
        }
        if viewport_id == Self::history_viewport_id() {
            return Some(Self::embedded_window_layer_from_title("Operation History"));
        }
        if viewport_id == Self::prepare_genome_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(egui::Id::unique((
                "hosted_prepare_genome_window",
                viewport_id,
            ))));
        }
        if viewport_id == Self::retrieve_genome_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(egui::Id::unique((
                "hosted_retrieve_genome_window",
                viewport_id,
            ))));
        }
        if viewport_id == Self::blast_genome_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(egui::Id::unique((
                "hosted_blast_genome_window",
                viewport_id,
            ))));
        }
        if viewport_id == Self::bed_track_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(egui::Id::unique((
                "hosted_bed_track_window",
                viewport_id,
            ))));
        }
        if viewport_id == Self::gibson_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(egui::Id::unique((
                "hosted_gibson_window",
                viewport_id,
            ))));
        }
        if viewport_id == Self::arrangement_gel_preview_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(egui::Id::unique((
                "hosted_arrangement_gel_preview_window",
                viewport_id,
            ))));
        }
        if viewport_id == Self::gel_image_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::gel_image_window_id(),
            ));
        }
        if viewport_id == Self::pcr_design_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(egui::Id::unique((
                "hosted_pcr_design_window",
                viewport_id,
            ))));
        }
        if viewport_id == Self::sequencing_confirmation_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(egui::Id::unique((
                "hosted_sequencing_confirmation_window",
                viewport_id,
            ))));
        }
        if viewport_id == Self::planning_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(egui::Id::unique((
                "hosted_planning_window",
                viewport_id,
            ))));
        }
        if viewport_id == Self::routine_assistant_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::hosted_routine_assistant_window_id(),
            ));
        }
        if viewport_id == Self::agent_assistant_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(
                Self::hosted_agent_assistant_window_id(),
            ));
        }
        if viewport_id == Self::uniprot_viewport_id() {
            return Some(Self::embedded_window_layer_from_window_id(egui::Id::unique((
                "hosted_uniprot_window",
                viewport_id,
            ))));
        }
        if viewport_id == Self::genbank_viewport_id() {
            return Some(Self::embedded_window_layer_from_title(
                "GenBank / dbSNP Fetch",
            ));
        }
        if let Some(tool) = self.registered_tools().find(|t| t.entry.viewport_id == viewport_id) {
            return Some(tool.layer);
        }
        if self.windows.contains_key(&viewport_id) {
            return Some(Self::embedded_window_layer_from_window_id(egui::Id::unique((
                "hosted_sequence_window_v2",
                viewport_id,
            ))));
        }
        self.windows
            .values()
            .find_map(|window| {
                window
                    .read()
                    .ok()
                    .and_then(|guard| guard.embedded_auxiliary_window_layer_id(viewport_id))
            })
            .or_else(|| {
                self.detached_auxiliary_window_hosts
                    .values()
                    .find_map(|window| {
                        window
                            .read()
                            .ok()
                            .and_then(|guard| guard.embedded_auxiliary_window_layer_id(viewport_id))
                    })
            })
    }

    fn open_window_model_signature(&self, engine_structural_revision: u64) -> Option<u64> {
        let mut hasher = DefaultHasher::new();
        self.root_engine_summary_cache
            .engine_identity
            .hash(&mut hasher);
        engine_structural_revision.hash(&mut hasher);
        self.current_project_path.hash(&mut hasher);
        Self::stored_project_name(self.engine.read().ok()?.state()).hash(&mut hasher);
        for topic in self.open_tool_topics() {
            topic.hash(&mut hasher);
        }
        self.ui_language.label().hash(&mut hasher);
        self.show_about_details_dialog.hash(&mut hasher);
        if self.show_rack_dialog {
            self.rack_view_rack_id.hash(&mut hasher);
        }
        if self.show_rack_labels_preview_dialog {
            self.rack_labels_preview_title().hash(&mut hasher);
        }
        self.show_configuration_dialog.hash(&mut hasher);
        self.show_help_dialog.hash(&mut hasher);
        if self.show_help_dialog {
            self.active_help_title().hash(&mut hasher);
        }
        self.show_command_palette_dialog.hash(&mut hasher);
        self.sequence_preview.is_visible().hash(&mut hasher);
        self.external_services_ui.show_panel.hash(&mut hasher);
        self.protein_expression_ui.open.hash(&mut hasher);
        self.rna_panel_ui.open.hash(&mut hasher);
        self.gene_set_inspector.show_panel.hash(&mut hasher);
        self.evidence_preparation_panel.show_panel.hash(&mut hasher);
        self.history_ui.show_panel.hash(&mut hasher);
        self.show_jobs_panel.hash(&mut hasher);
        self.show_reference_genome_prepare_dialog.hash(&mut hasher);
        self.show_reference_genome_retrieve_dialog.hash(&mut hasher);
        self.show_reference_genome_blast_dialog.hash(&mut hasher);
        self.genome_dialog_scope.prepare_title().hash(&mut hasher);
        self.show_genome_bed_track_dialog.hash(&mut hasher);
        self.show_gibson_dialog.hash(&mut hasher);
        self.show_arrangement_gel_preview_dialog.hash(&mut hasher);
        self.gel_image_editor.open.hash(&mut hasher);
        if self.show_arrangement_gel_preview_dialog {
            self.arrangement_gel_preview
                .arrangement_title
                .hash(&mut hasher);
        }
        self.show_pcr_design_dialog.hash(&mut hasher);
        if self.show_pcr_design_dialog {
            self.pcr_design_seq_id.hash(&mut hasher);
        }
        self.show_sequencing_confirmation_dialog.hash(&mut hasher);
        if self.show_sequencing_confirmation_dialog {
            self.sequencing_confirmation_seq_id.hash(&mut hasher);
        }
        self.show_planning_dialog.hash(&mut hasher);
        self.nanostructure_inspector.open.hash(&mut hasher);
        self.duplex_resection_preview.open.hash(&mut hasher);
        self.show_routine_assistant_dialog.hash(&mut hasher);
        self.show_agent_assistant_dialog.hash(&mut hasher);
        self.show_jaspar_expert_dialog.hash(&mut hasher);
        self.show_new_sequence_dialog.hash(&mut hasher);
        self.show_uniprot_dialog.hash(&mut hasher);
        self.show_genbank_dialog.hash(&mut hasher);

        let mut window_signature = 0_u64;
        for (map_kind, windows) in [
            (0_u8, &self.windows),
            (1_u8, &self.detached_auxiliary_window_hosts),
        ] {
            for (viewport_id, window) in windows {
                let window = window.read().ok()?;
                let mut item_hasher = DefaultHasher::new();
                map_kind.hash(&mut item_hasher);
                viewport_id.hash(&mut item_hasher);
                window
                    .open_window_registry_signature()?
                    .hash(&mut item_hasher);
                window_signature = window_signature.wrapping_add(item_hasher.finish());
            }
        }
        self.windows.len().hash(&mut hasher);
        self.detached_auxiliary_window_hosts.len().hash(&mut hasher);
        window_signature.hash(&mut hasher);
        Some(hasher.finish())
    }

    fn build_open_window_model(&self) -> OpenWindowModel {
        let mut entries = vec![OpenWindowEntry {
            native_menu_key: Self::native_menu_key_for_viewport(ViewportId::ROOT),
            viewport_id: ViewportId::ROOT,
            help_topic: HelpTopic::MainWindow,
            title: format!("Main Window — {}", self.current_project_name()),
            detail: "Project workspace".to_string(),
        }];
        entries.extend(self.registered_tools().map(|tool| tool.entry));

        if self.show_configuration_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::configuration_viewport_id(),
                ),
                viewport_id: Self::configuration_viewport_id(),
                help_topic: HelpTopic::Configuration,
                title: "Configuration".to_string(),
                detail: "External tools and graphics defaults".to_string(),
            });
        }
        if self.show_help_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(Self::help_viewport_id()),
                viewport_id: Self::help_viewport_id(),
                help_topic: HelpTopic::Help,
                title: format!("Help — {}", self.active_help_title()),
                detail: "GUI/CLI manual".to_string(),
            });
        }
        if self.show_command_palette_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::command_palette_viewport_id(),
                ),
                viewport_id: Self::command_palette_viewport_id(),
                help_topic: HelpTopic::CommandPalette,
                title: "Command Palette".to_string(),
                detail: "Action launcher".to_string(),
            });
        }
        if self.protein_expression_ui.open {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::protein_expression_viewport_id(),
                ),
                viewport_id: Self::protein_expression_viewport_id(),
                help_topic: HelpTopic::ProteinExpression,
                title: "Protein Expression Handoff".into(),
                detail: "Read-only product, requirements and provider-binding review".into(),
            });
        }
        if self.sequence_preview.is_visible() {
            let viewport_id = Self::sequence_preview_viewport_id();
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(viewport_id),
                viewport_id,
                help_topic: HelpTopic::SequencePreview,
                title: super::sequence_preview::PREVIEW_TITLE.into(),
                detail: "Read-only local file preview".into(),
            });
        }
        if self.rna_panel_ui.open {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(Self::rna_panel_viewport_id()),
                viewport_id: Self::rna_panel_viewport_id(),
                help_topic: HelpTopic::RnaPanel,
                title: "RNA Read Panel".into(),
                detail: "Multi-locus annotated reference panel preparation".into(),
            });
        }
        if self.external_services_ui.show_panel {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::external_services_viewport_id(),
                ),
                viewport_id: Self::external_services_viewport_id(),
                help_topic: HelpTopic::ExternalServices,
                title: "External Services".to_string(),
                detail: "Provider catalog, preflight, and quote handoff workspace".to_string(),
            });
        }
        if self.gene_set_inspector.show_panel {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::gene_set_inspector_viewport_id(),
                ),
                viewport_id: Self::gene_set_inspector_viewport_id(),
                help_topic: HelpTopic::GeneSets,
                title: "Gene Set Inspector".to_string(),
                detail: "Gene-set resolution, audit, and collection operations".to_string(),
            });
        }
        if self.evidence_preparation_panel.show_panel {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::evidence_preparation_viewport_id(),
                ),
                viewport_id: Self::evidence_preparation_viewport_id(),
                help_topic: HelpTopic::EvidencePreparation,
                title: "Evidence Preparation".to_string(),
                detail: "TP73 evidence-viewer proof material preparation".to_string(),
            });
        }
        if self.history_ui.show_panel {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(Self::history_viewport_id()),
                viewport_id: Self::history_viewport_id(),
                help_topic: HelpTopic::History,
                title: "Operation History".to_string(),
                detail: "Undo/redo operation log".to_string(),
            });
        }
        if self.show_jobs_panel {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::background_jobs_viewport_id(),
                ),
                viewport_id: Self::background_jobs_viewport_id(),
                help_topic: HelpTopic::Jobs,
                title: "Background Jobs".to_string(),
                detail: "Progress, cancellation, and retry snapshots".to_string(),
            });
        }
        if self.show_reference_genome_prepare_dialog {
            let scope = self.genome_dialog_scope;
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::prepare_genome_viewport_id(),
                ),
                viewport_id: Self::prepare_genome_viewport_id(),
                help_topic: HelpTopic::GenomePrepare,
                title: scope.prepare_title().to_string(),
                detail: format!("{} preparation", scope.description()),
            });
        }
        if self.show_reference_genome_retrieve_dialog {
            let scope = self.genome_dialog_scope;
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::retrieve_genome_viewport_id(),
                ),
                viewport_id: Self::retrieve_genome_viewport_id(),
                help_topic: HelpTopic::GenomeRetrieve,
                title: scope.retrieve_title().to_string(),
                detail: format!(
                    "Gene/region extraction from prepared {} indices",
                    scope.description()
                ),
            });
        }
        if self.show_reference_genome_blast_dialog {
            let scope = self.genome_dialog_scope;
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::blast_genome_viewport_id(),
                ),
                viewport_id: Self::blast_genome_viewport_id(),
                help_topic: HelpTopic::GenomeBlast,
                title: scope.blast_title().to_string(),
                detail: format!("BLAST against prepared {} indices", scope.description()),
            });
        }
        if self.show_genome_bed_track_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(Self::bed_track_viewport_id()),
                viewport_id: Self::bed_track_viewport_id(),
                help_topic: HelpTopic::GenomeTracks,
                title: "Import Genome Tracks".to_string(),
                detail: "Import BED/BigWig/VCF track overlays".to_string(),
            });
        }
        if self.show_gibson_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(Self::gibson_viewport_id()),
                viewport_id: Self::gibson_viewport_id(),
                help_topic: HelpTopic::Gibson,
                title: "Gibson".to_string(),
                detail: "Destination-first Gibson planning with primers and a planned mechanism graphic"
                    .to_string(),
            });
        }
        if self.nanostructure_inspector.open {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::nanostructure_viewport_id(),
                ),
                viewport_id: Self::nanostructure_viewport_id(),
                help_topic: HelpTopic::Nanostructure,
                title: "DNA Nanostructure Inspector".to_string(),
                detail: "Read-only routing, crossover, indel, and format-loss view".to_string(),
            });
        }
        if self.duplex_resection_preview.open {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::duplex_resection_viewport_id(),
                ),
                viewport_id: Self::duplex_resection_viewport_id(),
                help_topic: HelpTopic::DuplexResection,
                title: "5′-End Resection Preview".to_string(),
                detail: "Read-only exact idealised duplex-end geometry".to_string(),
            });
        }
        if self.show_arrangement_gel_preview_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::arrangement_gel_preview_viewport_id(),
                ),
                viewport_id: Self::arrangement_gel_preview_viewport_id(),
                help_topic: HelpTopic::SerialGel,
                title: self.arrangement_gel_preview_title(),
                detail: "Serial gel preview with live ladder selection".to_string(),
            });
        }
        if self.gel_image_editor.open {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(Self::gel_image_viewport_id()),
                viewport_id: Self::gel_image_viewport_id(),
                help_topic: HelpTopic::GelImage,
                title: "Gel Image Analysis".into(),
                detail: "Measured gel lanes, confirmed ladder calibration and band sizing".into(),
            });
        }
        if self.show_pcr_design_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(Self::pcr_design_viewport_id()),
                viewport_id: Self::pcr_design_viewport_id(),
                help_topic: HelpTopic::PcrDesign,
                title: if self.pcr_design_seq_id.trim().is_empty() {
                    "PCR Designer".to_string()
                } else {
                    format!("PCR Designer — {}", self.pcr_design_seq_id.trim())
                },
                detail: "Paint-first pair-PCR specialist".to_string(),
            });
        }
        if self.show_sequencing_confirmation_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::sequencing_confirmation_viewport_id(),
                ),
                viewport_id: Self::sequencing_confirmation_viewport_id(),
                help_topic: HelpTopic::SequencingConfirmation,
                title: if self.sequencing_confirmation_seq_id.trim().is_empty() {
                    "Sequencing Confirmation".to_string()
                } else {
                    format!(
                        "Sequencing Confirmation — {}",
                        self.sequencing_confirmation_seq_id.trim()
                    )
                },
                detail: "Called-read construct confirmation specialist".to_string(),
            });
        }
        if self.show_planning_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(Self::planning_viewport_id()),
                viewport_id: Self::planning_viewport_id(),
                help_topic: HelpTopic::Planning,
                title: "Planning".to_string(),
                detail: "Planning profiles/objectives and sync suggestions".to_string(),
            });
        }
        if self.show_routine_assistant_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::routine_assistant_viewport_id(),
                ),
                viewport_id: Self::routine_assistant_viewport_id(),
                help_topic: HelpTopic::RoutineAssistant,
                title: "Routine Assistant".to_string(),
                detail: "Staged routine selection, preflight, and execution".to_string(),
            });
        }
        if self.show_agent_assistant_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::agent_assistant_viewport_id(),
                ),
                viewport_id: Self::agent_assistant_viewport_id(),
                help_topic: HelpTopic::AgentAssistant,
                title: "Agent Assistant".to_string(),
                detail: "Agent chat and per-reply command execution".to_string(),
            });
        }
        if self.show_jaspar_expert_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::jaspar_expert_viewport_id(),
                ),
                viewport_id: Self::jaspar_expert_viewport_id(),
                help_topic: HelpTopic::Jaspar,
                title: "JASPAR Expert".to_string(),
                detail: "Motif registry, sequence-logo, and scoring diagnostics".to_string(),
            });
        }
        if self.show_new_sequence_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(
                    Self::new_sequence_viewport_id(),
                ),
                viewport_id: Self::new_sequence_viewport_id(),
                help_topic: HelpTopic::NewSequence,
                title: "New Sequence".to_string(),
                detail: "Typed/clipboard sequence creation".to_string(),
            });
        }
        if self.show_uniprot_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(Self::uniprot_viewport_id()),
                viewport_id: Self::uniprot_viewport_id(),
                help_topic: HelpTopic::ProteinEvidence,
                title: "Protein Evidence".to_string(),
                detail: "UniProt/Ensembl protein evidence fetch, import, and compare tools"
                    .to_string(),
            });
        }
        if self.show_genbank_dialog {
            entries.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(Self::genbank_viewport_id()),
                viewport_id: Self::genbank_viewport_id(),
                help_topic: HelpTopic::Genbank,
                title: "GenBank / dbSNP Fetch".to_string(),
                detail: "GenBank accession and dbSNP retrieval tool".to_string(),
            });
        }

        let mut sequence_windows = Vec::new();
        let mut auxiliary_windows = Vec::new();
        for (viewport_id, window) in &self.windows {
            let Ok(window_guard) = window.read() else {
                continue;
            };
            sequence_windows.push(OpenWindowEntry {
                native_menu_key: Self::native_menu_key_for_viewport(*viewport_id),
                viewport_id: *viewport_id,
                help_topic: HelpTopic::DnaViewer,
                title: window_guard.name(),
                detail: "Sequence map window".to_string(),
            });
            for (viewport_id, title, detail, help_topic) in
                window_guard.collect_open_auxiliary_window_entries_with_help()
            {
                auxiliary_windows.push(OpenWindowEntry {
                    help_topic,
                    native_menu_key: Self::native_menu_key_for_viewport(viewport_id),
                    viewport_id,
                    title,
                    detail,
                });
            }
        }
        sequence_windows.sort_by(|left, right| left.title.cmp(&right.title));
        entries.extend(sequence_windows);

        for window in self.detached_auxiliary_window_hosts.values() {
            let Ok(window_guard) = window.read() else {
                continue;
            };
            for (viewport_id, title, detail, help_topic) in
                window_guard.collect_open_auxiliary_window_entries_with_help()
            {
                auxiliary_windows.push(OpenWindowEntry {
                    help_topic,
                    native_menu_key: Self::native_menu_key_for_viewport(viewport_id),
                    viewport_id,
                    title,
                    detail,
                });
            }
        }
        auxiliary_windows.sort_by(|left, right| {
            left.title
                .cmp(&right.title)
                .then(left.detail.cmp(&right.detail))
        });
        let auxiliary_titles = auxiliary_windows
            .iter()
            .map(|entry| entry.title.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        entries.extend(auxiliary_windows);
        let native_entries = entries
            .iter()
            .map(|entry| (entry.native_menu_key, entry.title.clone()))
            .collect();
        let native_key_to_viewport = entries
            .iter()
            .map(|entry| (entry.native_menu_key, entry.viewport_id))
            .collect();
        OpenWindowModel {
            entries,
            native_entries,
            native_key_to_viewport,
            auxiliary_titles,
        }
    }

    pub(super) fn refresh_open_window_model_cache(&mut self) {
        let structural_revision = self.root_engine_summary_cache.structural_revision;
        let Some(signature) = self.open_window_model_signature(structural_revision) else {
            return;
        };
        if self.open_window_model_cache.signature == Some(signature) {
            self.open_window_model_cache.hits = self.open_window_model_cache.hits.saturating_add(1);
            return;
        }
        let model = Arc::new(self.build_open_window_model());
        self.native_window_key_to_viewport = model.native_key_to_viewport.clone();
        self.open_window_model_cache.signature = Some(signature);
        self.open_window_model_cache.model = model;
        self.open_window_model_cache.misses = self.open_window_model_cache.misses.saturating_add(1);
    }

    pub(super) fn collect_open_window_entries(&self) -> Vec<OpenWindowEntry> {
        self.build_open_window_model().entries
    }

    pub(super) fn reset_root_auxiliary_areas_if_legacy_title_layers_visible(
        &mut self,
        ctx: &egui::Context,
    ) -> bool {
        if self.open_window_model_cache.signature.is_none() {
            self.refresh_root_engine_summary_cache();
            self.refresh_open_window_model_cache();
        }
        let has_stale_auxiliary_title_layer = self
            .open_window_model_cache
            .model
            .auxiliary_titles
            .iter()
            .any(|title| {
                let layer_id = Self::stale_hosted_window_title_layer_id(title);
                ctx.memory(|mem| mem.areas().is_visible(&layer_id))
            });
        if has_stale_auxiliary_title_layer {
            ctx.memory_mut(|mem| mem.reset_areas());
            ctx.request_repaint();
            true
        } else {
            false
        }
    }

    pub(super) fn process_window_close_queue(&mut self) {
        let Ok(mut to_close) = self.windows_to_close.write() else {
            eprintln!("W GENtleApp: close-queue lock poisoned");
            return;
        };
        let queued_ids: Vec<ViewportId> = to_close.drain(..).collect();
        drop(to_close);

        for viewport_id in queued_ids {
            self.pending_focus_viewports.retain(|id| *id != viewport_id);
            self.pending_window_initial_positions.remove(&viewport_id);
            self.pending_window_open_timestamps.remove(&viewport_id);
            self.pending_viewport_focus_timestamps.remove(&viewport_id);

            let Some(window) = self.windows.remove(&viewport_id) else {
                self.detached_auxiliary_window_hosts.remove(&viewport_id);
                continue;
            };
            if let Some(seq_id) = window.read().ok().and_then(|guard| guard.sequence_id()) {
                self.sequence_window_open_runtime_frames.remove(&seq_id);
            }
            let keep_auxiliary_host_alive = window
                .read()
                .ok()
                .map(|guard| guard.has_open_auxiliary_windows())
                .unwrap_or(false);
            if keep_auxiliary_host_alive {
                self.detached_auxiliary_window_hosts
                    .insert(viewport_id, window);
            }
        }
    }

    pub(super) fn render_detached_auxiliary_window_hosts(&mut self, ctx: &egui::Context) {
        let visible_auxiliary_viewports = self
            .windows
            .values()
            .flat_map(|window| {
                window
                    .read()
                    .ok()
                    .map(|guard| {
                        guard
                            .collect_open_auxiliary_window_entries()
                            .into_iter()
                            .map(|(viewport_id, _, _)| viewport_id)
                            .collect::<Vec<_>>()
                    })
                    .unwrap_or_default()
            })
            .collect::<HashSet<_>>();
        let detached_hosts = self
            .detached_auxiliary_window_hosts
            .iter()
            .map(|(viewport_id, window)| (*viewport_id, window.clone()))
            .collect::<Vec<_>>();
        let mut stale_hosts = Vec::new();
        for (viewport_id, window) in detached_hosts {
            let detached_auxiliary_viewports = window
                .read()
                .ok()
                .map(|guard| {
                    guard
                        .collect_open_auxiliary_window_entries()
                        .into_iter()
                        .map(|(aux_viewport_id, _, _)| aux_viewport_id)
                        .collect::<Vec<_>>()
                })
                .unwrap_or_default();
            if detached_auxiliary_viewports
                .iter()
                .any(|aux_viewport_id| visible_auxiliary_viewports.contains(aux_viewport_id))
            {
                stale_hosts.push(viewport_id);
                continue;
            }
            let update_result = catch_unwind(AssertUnwindSafe(|| {
                if let Ok(mut guard) = window.write() {
                    guard.update_auxiliary_windows_only(ctx);
                } else {
                    eprintln!("W GENtleApp: detached auxiliary host lock poisoned");
                }
            }));
            if update_result.is_err() {
                eprintln!(
                    "E GENtleApp: recovered from panic while updating detached auxiliary host"
                );
            }
            let keep_host = window
                .read()
                .ok()
                .map(|guard| guard.has_open_auxiliary_windows())
                .unwrap_or(false);
            if !keep_host {
                stale_hosts.push(viewport_id);
            }
        }
        for viewport_id in stale_hosts {
            self.detached_auxiliary_window_hosts.remove(&viewport_id);
            self.pending_focus_viewports.retain(|id| *id != viewport_id);
        }
    }

    fn window_owns_auxiliary_viewport(
        window: &Arc<RwLock<Window>>,
        viewport_id: ViewportId,
    ) -> bool {
        window
            .read()
            .ok()
            .map(|guard| {
                guard
                    .collect_open_auxiliary_window_entries()
                    .iter()
                    .any(|(aux_viewport_id, _, _)| *aux_viewport_id == viewport_id)
            })
            .unwrap_or(false)
    }

    fn request_auxiliary_window_focus(&mut self, viewport_id: ViewportId) -> Option<ViewportId> {
        let visible_owner = self
            .windows
            .iter()
            .find(|(_, window)| Self::window_owns_auxiliary_viewport(window, viewport_id))
            .map(|(owner_viewport_id, window)| (*owner_viewport_id, window.clone()));
        if let Some((owner_viewport_id, window)) = visible_owner {
            if let Ok(mut guard) = window.write() {
                guard.request_focus_auxiliary_window(viewport_id);
            }
            return Some(owner_viewport_id);
        }

        let detached_owner = self
            .detached_auxiliary_window_hosts
            .values()
            .find(|window| Self::window_owns_auxiliary_viewport(window, viewport_id))
            .cloned();
        if let Some(window) = detached_owner
            && let Ok(mut guard) = window.write()
        {
            guard.request_focus_auxiliary_window(viewport_id);
        }
        None
    }

    pub(super) fn focus_window_viewport(&mut self, ctx: &egui::Context, viewport_id: ViewportId) {
        let auxiliary_owner_viewport = self.request_auxiliary_window_focus(viewport_id);
        let embedded_auxiliary_focus = ctx.embed_viewports() && auxiliary_owner_viewport.is_some();
        if let Some(owner_viewport_id) = auxiliary_owner_viewport {
            if ctx.embed_viewports() {
                if let Some(layer_id) =
                    self.embedded_window_layer_id_for_viewport(owner_viewport_id)
                {
                    ctx.move_to_top(layer_id);
                }
                ctx.send_viewport_cmd_to(ViewportId::ROOT, egui::ViewportCommand::Visible(true));
                ctx.send_viewport_cmd_to(ViewportId::ROOT, egui::ViewportCommand::Focus);
            } else {
                self.queue_focus_viewport(owner_viewport_id);
                ctx.send_viewport_cmd_to(owner_viewport_id, egui::ViewportCommand::Visible(true));
                ctx.send_viewport_cmd_to(owner_viewport_id, egui::ViewportCommand::Focus);
            }
        }

        if viewport_id == Self::configuration_viewport_id() {
            self.show_configuration_dialog = true;
        } else if viewport_id == Self::help_viewport_id() {
            self.show_help_dialog = true;
        } else if viewport_id == Self::command_palette_viewport_id() {
            self.show_command_palette_dialog = true;
            self.command_palette_focus_query = true;
        } else if viewport_id == Self::protein_expression_viewport_id() {
            self.protein_expression_ui.open = true;
        } else if viewport_id == Self::rna_panel_viewport_id() {
            self.rna_panel_ui.open = true;
        } else if viewport_id == Self::external_services_viewport_id() {
            self.external_services_ui.show_panel = true;
        } else if viewport_id == Self::gene_set_inspector_viewport_id() {
            self.gene_set_inspector.show_panel = true;
        } else if viewport_id == Self::history_viewport_id() {
            self.history_ui.show_panel = true;
        } else if viewport_id == Self::prepare_genome_viewport_id() {
            self.show_reference_genome_prepare_dialog = true;
        } else if viewport_id == Self::retrieve_genome_viewport_id() {
            self.show_reference_genome_retrieve_dialog = true;
        } else if viewport_id == Self::blast_genome_viewport_id() {
            self.show_reference_genome_blast_dialog = true;
        } else if viewport_id == Self::bed_track_viewport_id() {
            self.show_genome_bed_track_dialog = true;
        } else if viewport_id == Self::gibson_viewport_id() {
            self.show_gibson_dialog = true;
        } else if viewport_id == Self::nanostructure_viewport_id() {
            self.nanostructure_inspector.open = true;
        } else if viewport_id == Self::duplex_resection_viewport_id() {
            self.duplex_resection_preview.open = true;
        } else if viewport_id == Self::pcr_design_viewport_id() {
            self.show_pcr_design_dialog = true;
        } else if viewport_id == Self::sequencing_confirmation_viewport_id() {
            self.show_sequencing_confirmation_dialog = true;
        } else if viewport_id == Self::planning_viewport_id() {
            self.show_planning_dialog = true;
        } else if viewport_id == Self::routine_assistant_viewport_id() {
            self.show_routine_assistant_dialog = true;
        } else if viewport_id == Self::agent_assistant_viewport_id() {
            self.show_agent_assistant_dialog = true;
        } else if viewport_id == Self::uniprot_viewport_id() {
            self.show_uniprot_dialog = true;
        } else if viewport_id == Self::new_sequence_viewport_id() {
            self.show_new_sequence_dialog = true;
        } else if viewport_id == Self::genbank_viewport_id() {
            self.show_genbank_dialog = true;
        }

        let hosted_only = !ctx.embed_viewports() && self.registered_tools().any(|tool| {
            tool.entry.viewport_id == viewport_id && tool.host != ToolHost::Detachable
        });
        let focused_embedded_host = if (ctx.embed_viewports() || hosted_only)
            && let Some(layer_id) = self.embedded_window_layer_id_for_viewport(viewport_id)
        {
            ctx.move_to_top(layer_id);
            ctx.send_viewport_cmd_to(ViewportId::ROOT, egui::ViewportCommand::Visible(true));
            ctx.send_viewport_cmd_to(ViewportId::ROOT, egui::ViewportCommand::Focus);
            true
        } else {
            false
        };
        if !embedded_auxiliary_focus && !focused_embedded_host {
            ctx.send_viewport_cmd_to(viewport_id, egui::ViewportCommand::Visible(true));
            ctx.send_viewport_cmd_to(viewport_id, egui::ViewportCommand::Focus);
        }
        ctx.request_repaint();
        self.set_active_window_viewport(viewport_id);
    }

    pub(super) fn deferred_window_position(index: usize) -> Pos2 {
        const CASCADE_STEP_PX: f32 = 48.0;
        const CASCADE_SLOTS: usize = 6;
        let offset = (index % CASCADE_SLOTS) as f32 * CASCADE_STEP_PX;
        Pos2 {
            x: offset,
            y: offset,
        }
    }

    pub(super) fn register_window(&mut self, mut window: Window) -> ViewportId {
        if let Some(seq_id) = window.sequence_id()
            && let Some(frame) = self.sequence_window_open_runtime_frames.get(&seq_id)
        {
            frame.update_phase("viewport-created");
        }
        let id = format!("Viewport {}", self.viewport_id_counter);
        let id = ViewportId::from_hash_of(id);
        let position = Self::deferred_window_position(self.viewport_id_counter);
        self.viewport_id_counter += 1;
        self.mark_viewport_open_requested(id);
        self.pending_window_initial_positions.insert(id, position);
        window.set_window_scope_id(format!("{id:?}"));
        self.windows.insert(id, Arc::new(RwLock::new(window)));
        self.queue_focus_viewport(id);
        id
    }
}
