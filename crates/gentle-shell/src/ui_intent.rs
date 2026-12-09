//! Shared GUI intent vocabulary for shell-like adapters.
//!
//! The shell parser and external adapters use this small catalog to refer to
//! GUI destinations without depending on egui or the root application crate.

use serde::{Deserialize, Serialize};

/// GUI-facing UI-intent verb emitted by shell commands that ask an adapter to
/// open, focus, or close a specific tool surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum UiIntentAction {
    Open,
    Focus,
    Close,
}

impl UiIntentAction {
    /// Stable machine-readable spelling used in shell output payloads.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Open => "open",
            Self::Focus => "focus",
            Self::Close => "close",
        }
    }

    /// Parse stable shell spellings and common action aliases.
    pub fn parse(raw: &str) -> Option<Self> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "open" | "show" | "launch" => Some(Self::Open),
            "focus" | "activate" | "raise" => Some(Self::Focus),
            "close" | "hide" | "dismiss" => Some(Self::Close),
            _ => None,
        }
    }
}

/// Stable subsection vocabulary for GENtle's global Configuration window.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum UiConfigurationSection {
    #[default]
    ExternalApplications,
    AgentSystems,
    Microarrays,
    Graphics,
    Language,
}

const UI_CONFIGURATION_SECTIONS: [UiConfigurationSection; UiConfigurationSection::COUNT] = [
    UiConfigurationSection::ExternalApplications,
    UiConfigurationSection::AgentSystems,
    UiConfigurationSection::Microarrays,
    UiConfigurationSection::Graphics,
    UiConfigurationSection::Language,
];

impl UiConfigurationSection {
    /// Number of stable global configuration sections.
    pub const COUNT: usize = 5;

    /// Stable section order shared by GUI and agent discoverability.
    pub fn all() -> &'static [Self] {
        &UI_CONFIGURATION_SECTIONS
    }

    /// Parse stable shell spellings and common user-facing aliases.
    pub fn parse(raw: &str) -> Option<Self> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "external-applications" | "external_applications" | "applications" | "tools" => {
                Some(Self::ExternalApplications)
            }
            "agent-systems" | "agent_systems" | "agents" | "providers" => Some(Self::AgentSystems),
            "microarrays" | "microarray" | "arrays" => Some(Self::Microarrays),
            "graphics" | "display" => Some(Self::Graphics),
            "language" | "locale" => Some(Self::Language),
            _ => None,
        }
    }

    /// Stable machine-readable spelling used in shell commands and payloads.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::ExternalApplications => "external-applications",
            Self::AgentSystems => "agent-systems",
            Self::Microarrays => "microarrays",
            Self::Graphics => "graphics",
            Self::Language => "language",
        }
    }

    /// Short human-facing section title.
    pub fn title(self) -> &'static str {
        match self {
            Self::ExternalApplications => "External Applications",
            Self::AgentSystems => "Agent Systems",
            Self::Microarrays => "Microarrays",
            Self::Graphics => "Graphics",
            Self::Language => "Language",
        }
    }

    /// Bounded help text suitable for agent and command-catalog contexts.
    pub fn detail(self) -> &'static str {
        match self {
            Self::ExternalApplications => {
                "Configure external executables used by local analysis workflows."
            }
            Self::AgentSystems => {
                "Configure agent providers, endpoints, credentials, models, and runtime limits."
            }
            Self::Microarrays => {
                "Configure microarray annotation libraries and local analysis defaults."
            }
            Self::Graphics => "Configure display, track, and window appearance defaults.",
            Self::Language => "Choose the visible GENtle interface language.",
        }
    }
}

/// GUI-facing UI-intent destination understood by adapter shells.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum UiIntentTarget {
    OpenSequence,
    SequencePreview,
    RecentProject,
    TutorialProject,
    TutorialGuide,
    Configuration,
    PreparedReferences,
    PrepareReferenceGenome,
    RetrieveGenomeSequence,
    BlastGenomeSequence,
    ImportGenomeTrack,
    FeatureLocationEditor,
    SavedGenomicRegions,
    PcrDesign,
    SequencingConfirmation,
    AgentAssistant,
    PrepareHelperGenome,
    RetrieveHelperSequence,
    BlastHelperSequence,
    GelImageEditor,
    TssView,
    SplicingExpert,
    ProteinExpressionHandoff,
    RnaReadPanel,
    BenchCalculator,
}

const UI_INTENT_TARGETS: [UiIntentTarget; UiIntentTarget::COUNT] = [
    UiIntentTarget::OpenSequence,
    UiIntentTarget::SequencePreview,
    UiIntentTarget::RecentProject,
    UiIntentTarget::TutorialProject,
    UiIntentTarget::TutorialGuide,
    UiIntentTarget::Configuration,
    UiIntentTarget::PreparedReferences,
    UiIntentTarget::PrepareReferenceGenome,
    UiIntentTarget::RetrieveGenomeSequence,
    UiIntentTarget::BlastGenomeSequence,
    UiIntentTarget::ImportGenomeTrack,
    UiIntentTarget::FeatureLocationEditor,
    UiIntentTarget::SavedGenomicRegions,
    UiIntentTarget::PcrDesign,
    UiIntentTarget::SequencingConfirmation,
    UiIntentTarget::AgentAssistant,
    UiIntentTarget::PrepareHelperGenome,
    UiIntentTarget::RetrieveHelperSequence,
    UiIntentTarget::BlastHelperSequence,
    UiIntentTarget::GelImageEditor,
    UiIntentTarget::TssView,
    UiIntentTarget::SplicingExpert,
    UiIntentTarget::ProteinExpressionHandoff,
    UiIntentTarget::RnaReadPanel,
    UiIntentTarget::BenchCalculator,
];

const UI_INTENT_ACTION_NAMES: [&str; 3] = ["open", "focus", "close"];
const UI_INTENT_OPEN_ACTION_NAMES: [&str; 1] = ["open"];
const UI_INTENT_FILE_PICKER_ACTION_NAMES: [&str; 2] = ["open", "focus"];
const UI_INTENT_ARGUMENT_GENOME_ID: UiIntentArgument = UiIntentArgument {
    name: "genome_id",
    required: false,
    detail: "Preferred prepared genome/reference identifier to select or focus when the host supports it.",
};
const UI_INTENT_ARGUMENT_HELPERS: UiIntentArgument = UiIntentArgument {
    name: "helpers",
    required: false,
    detail: "Query helper-genome catalogs and caches instead of reference-genome catalogs and caches.",
};
const UI_INTENT_ARGUMENT_CATALOG_PATH: UiIntentArgument = UiIntentArgument {
    name: "catalog_path",
    required: false,
    detail: "Override path to the prepared-genome catalog used for prepared-reference selection.",
};
const UI_INTENT_ARGUMENT_CACHE_DIR: UiIntentArgument = UiIntentArgument {
    name: "cache_dir",
    required: false,
    detail: "Override prepared-genome cache directory used for prepared-reference selection.",
};
const UI_INTENT_ARGUMENT_FILTER: UiIntentArgument = UiIntentArgument {
    name: "filter",
    required: false,
    detail: "Case-insensitive text filter applied to prepared-reference catalog rows.",
};
const UI_INTENT_ARGUMENT_SPECIES: UiIntentArgument = UiIntentArgument {
    name: "species",
    required: false,
    detail: "Species token used to narrow prepared-reference selection or latest lookup.",
};
const UI_INTENT_ARGUMENT_LATEST: UiIntentArgument = UiIntentArgument {
    name: "latest",
    required: false,
    detail: "Prefer the latest matching prepared reference when deterministic selection is available.",
};
const UI_INTENT_ARGUMENT_RECENT_OR_CHAPTER_ID: UiIntentArgument = UiIntentArgument {
    name: "item_id",
    required: true,
    detail: "Opaque recent-project id or stable tutorial chapter id supplied by the GUI host context.",
};
const UI_INTENT_ARGUMENT_TUTORIAL_ID: UiIntentArgument = UiIntentArgument {
    name: "item_id",
    required: true,
    detail: "Stable tutorial catalog id supplied by the GUI host context.",
};
const UI_INTENT_ARGUMENT_CONFIGURATION_SECTION: UiIntentArgument = UiIntentArgument {
    name: "section",
    required: false,
    detail: "Configuration section: external-applications, agent-systems, microarrays, graphics, or language.",
};
const UI_INTENT_OPTIONAL_ARGUMENTS_DEFAULT: [&str; 1] = ["genome_id"];
const UI_INTENT_OPTIONAL_ARGUMENTS_NONE: [&str; 0] = [];
const UI_INTENT_OPTIONAL_ARGUMENTS_TSS: [&str; 3] = ["collection_id", "report_path", "matrix_ids"];
const UI_INTENT_OPTIONAL_ARGUMENTS_CONFIGURATION: [&str; 1] = ["section"];
const UI_INTENT_OPTIONAL_ARGUMENTS_PREPARED_REFERENCES: [&str; 7] = [
    "genome_id",
    "helpers",
    "catalog_path",
    "cache_dir",
    "filter",
    "species",
    "latest",
];
const UI_INTENT_ARGUMENTS_DEFAULT: [UiIntentArgument; 1] = [UI_INTENT_ARGUMENT_GENOME_ID];
const UI_INTENT_ARGUMENTS_NONE: [UiIntentArgument; 0] = [];
const UI_INTENT_ARGUMENTS_SPLICING: [UiIntentArgument; 2] = [
    UiIntentArgument {
        name: "seq_id",
        required: true,
        detail: "Loaded annotated sequence id; never infer from the active window.",
    },
    UiIntentArgument {
        name: "feature_id",
        required: true,
        detail: "Zero-based feature id from features query; selects the same splicing group as inspect-feature-expert SEQ_ID splicing FEATURE_ID.",
    },
];
const UI_INTENT_ARGUMENTS_TSS: [UiIntentArgument; 3] = [
    UiIntentArgument {
        name: "collection_id",
        required: false,
        detail: "Use --collection COLLECTION_ID for a materialized TSS collection; opens/focuses/closes up to 32 explicit member windows instead of using the active viewer.",
    },
    UiIntentArgument {
        name: "report_path",
        required: false,
        detail: "Use --report REPORT_JSON with open/focus to attach the same bound TSS profile report as the GUI file-picker path. The active annotated TSS viewer validates reference, geometry and sequence hash; no rescoring or database query is performed.",
    },
    UiIntentArgument {
        name: "matrix_ids",
        required: false,
        detail: "Use --local-score ACCESSION[,ACCESSION...] with open/focus, optionally --score-kind KIND and --keep-negative, to compute locally scored curves for exact full-PFM accessions on the displayed window. Aliases, ALL and consensus fallback are refused. Locally computed lanes stay separate from an attached report and from imported evidence; for a headless file use promoters tss-view-svg instead.",
    },
];
const UI_INTENT_ARGUMENTS_RECENT_OR_CHAPTER_ID: [UiIntentArgument; 1] =
    [UI_INTENT_ARGUMENT_RECENT_OR_CHAPTER_ID];
const UI_INTENT_ARGUMENTS_TUTORIAL_ID: [UiIntentArgument; 1] = [UI_INTENT_ARGUMENT_TUTORIAL_ID];
const UI_INTENT_ARGUMENTS_CONFIGURATION: [UiIntentArgument; 1] =
    [UI_INTENT_ARGUMENT_CONFIGURATION_SECTION];
const UI_INTENT_ARGUMENTS_PREPARED_REFERENCES: [UiIntentArgument; 7] = [
    UI_INTENT_ARGUMENT_GENOME_ID,
    UI_INTENT_ARGUMENT_HELPERS,
    UI_INTENT_ARGUMENT_CATALOG_PATH,
    UI_INTENT_ARGUMENT_CACHE_DIR,
    UI_INTENT_ARGUMENT_FILTER,
    UI_INTENT_ARGUMENT_SPECIES,
    UI_INTENT_ARGUMENT_LATEST,
];

/// Stable per-argument discoverability contract for one GUI intent target.
#[derive(Debug, Clone, Copy, Serialize)]
pub struct UiIntentArgument {
    pub name: &'static str,
    pub required: bool,
    pub detail: &'static str,
}

/// Stable discoverability row for one GUI intent target.
#[derive(Debug, Clone, Serialize)]
pub struct UiIntentTargetCatalogRow {
    pub target: &'static str,
    pub title: &'static str,
    pub detail: &'static str,
    pub keywords: &'static str,
    pub menu_path: &'static str,
    pub actions: &'static [&'static str],
    // deprecated-once-consumers-migrate: use `arguments` for structured
    // name/required/detail metadata while keeping this compatibility surface.
    pub optional_arguments: &'static [&'static str],
    pub arguments: &'static [UiIntentArgument],
}

impl UiIntentTarget {
    /// Number of stable UI-intent destinations.
    pub const COUNT: usize = 25;

    /// Stable catalog order used by shell, MCP, and GUI discoverability.
    pub fn all() -> &'static [Self] {
        &UI_INTENT_TARGETS
    }

    /// Parse stable shell spellings and common aliases.
    pub fn parse(raw: &str) -> Option<Self> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "bench-calculator" | "bench_calculator" => Some(Self::BenchCalculator),
            "rna-read-panel" | "rna_read_panel" => Some(Self::RnaReadPanel),
            "protein-expression-handoff" | "protein_expression_handoff" => {
                Some(Self::ProteinExpressionHandoff)
            }
            "gel-image-editor" | "gel_image_editor" => Some(Self::GelImageEditor),
            "tss-view" | "tss_view" => Some(Self::TssView),
            "splicing-expert" | "splicing_expert" => Some(Self::SplicingExpert),
            "sequence-preview" => Some(Self::SequencePreview),
            "open-sequence" | "open_sequence" | "sequence-file" | "sequence_file" => {
                Some(Self::OpenSequence)
            }
            "recent-project" | "recent_project" | "previous-project" | "previous_project" => {
                Some(Self::RecentProject)
            }
            "tutorial-project" | "tutorial_project" | "tutorial" => Some(Self::TutorialProject),
            "tutorial-guide" | "tutorial_guide" | "tutorial-doc" | "tutorial_doc" => {
                Some(Self::TutorialGuide)
            }
            "configuration" | "settings" | "preferences" => Some(Self::Configuration),
            "prepared-references" | "prepared_references" | "prepared" => {
                Some(Self::PreparedReferences)
            }
            "prepare-reference-genome"
            | "prepare_reference_genome"
            | "prepare-genome"
            | "prepare_genome" => Some(Self::PrepareReferenceGenome),
            "retrieve-genome-sequence"
            | "retrieve_genome_sequence"
            | "retrieve-genome"
            | "retrieve_genome" => Some(Self::RetrieveGenomeSequence),
            "blast-genome-sequence" | "blast_genome_sequence" | "blast-genome" | "blast_genome" => {
                Some(Self::BlastGenomeSequence)
            }
            "import-genome-track" | "import_genome_track" | "genome-track" | "tracks-import" => {
                Some(Self::ImportGenomeTrack)
            }
            "feature-location-editor"
            | "feature_location_editor"
            | "edit-feature-location"
            | "edit_feature_location" => Some(Self::FeatureLocationEditor),
            "saved-genomic-regions"
            | "saved_genomic_regions"
            | "genomic-regions"
            | "genomic_regions"
            | "regions" => Some(Self::SavedGenomicRegions),
            "pcr-design" | "pcr_design" | "pcr" | "pcr-designer" | "pcr_designer" => {
                Some(Self::PcrDesign)
            }
            "sequencing-confirmation"
            | "sequencing_confirmation"
            | "seq-confirm"
            | "seq_confirm"
            | "sequence-confirmation" => Some(Self::SequencingConfirmation),
            "agent-assistant" | "agent_assistant" | "agent" => Some(Self::AgentAssistant),
            "prepare-helper-genome"
            | "prepare_helper_genome"
            | "prepare-helper"
            | "prepare_helper" => Some(Self::PrepareHelperGenome),
            "retrieve-helper-sequence"
            | "retrieve_helper_sequence"
            | "retrieve-helper"
            | "retrieve_helper" => Some(Self::RetrieveHelperSequence),
            "blast-helper-sequence" | "blast_helper_sequence" | "blast-helper" | "blast_helper" => {
                Some(Self::BlastHelperSequence)
            }
            _ => None,
        }
    }

    /// Stable machine-readable spelling used in shell output payloads.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::BenchCalculator => "bench-calculator",
            Self::ProteinExpressionHandoff => "protein-expression-handoff",
            Self::RnaReadPanel => "rna-read-panel",
            Self::GelImageEditor => "gel-image-editor",
            Self::TssView => "tss-view",
            Self::SplicingExpert => "splicing-expert",
            Self::OpenSequence => "open-sequence",
            Self::SequencePreview => "sequence-preview",
            Self::RecentProject => "recent-project",
            Self::TutorialProject => "tutorial-project",
            Self::TutorialGuide => "tutorial-guide",
            Self::Configuration => "configuration",
            Self::PreparedReferences => "prepared-references",
            Self::PrepareReferenceGenome => "prepare-reference-genome",
            Self::RetrieveGenomeSequence => "retrieve-genome-sequence",
            Self::BlastGenomeSequence => "blast-genome-sequence",
            Self::ImportGenomeTrack => "import-genome-track",
            Self::FeatureLocationEditor => "feature-location-editor",
            Self::SavedGenomicRegions => "saved-genomic-regions",
            Self::PcrDesign => "pcr-design",
            Self::SequencingConfirmation => "sequencing-confirmation",
            Self::AgentAssistant => "agent-assistant",
            Self::PrepareHelperGenome => "prepare-helper-genome",
            Self::RetrieveHelperSequence => "retrieve-helper-sequence",
            Self::BlastHelperSequence => "blast-helper-sequence",
        }
    }

    /// Stable human-facing title reused by UI-intent discovery surfaces.
    pub fn discoverability_title(self) -> &'static str {
        match self {
            Self::BenchCalculator => "Bench calculator",
            Self::ProteinExpressionHandoff => "Protein Expression Handoff",
            Self::RnaReadPanel => "RNA Read Panel",
            Self::GelImageEditor => "Gel Image Analysis",
            Self::TssView => "TSS / Regulatory View",
            Self::SplicingExpert => "Splicing Expert",
            Self::OpenSequence => "Open Sequence",
            Self::SequencePreview => "Preview Sequence File",
            Self::RecentProject => "Open Recent Project",
            Self::TutorialProject => "Open Tutorial Project",
            Self::TutorialGuide => "Open Tutorial Guide",
            Self::Configuration => "Configuration",
            Self::PreparedReferences => "Prepared References",
            Self::PrepareReferenceGenome => "Prepare Reference Genome",
            Self::RetrieveGenomeSequence => "Retrieve Genomic Sequence",
            Self::BlastGenomeSequence => "BLAST Genome Sequence",
            Self::ImportGenomeTrack => "Import Genome Track",
            Self::FeatureLocationEditor => "Feature Location Editor",
            Self::SavedGenomicRegions => "Saved Genomic Regions",
            Self::PcrDesign => "PCR Designer",
            Self::SequencingConfirmation => "Sequencing Confirmation",
            Self::AgentAssistant => "Agent Assistant",
            Self::PrepareHelperGenome => "Prepare Helper Genome",
            Self::RetrieveHelperSequence => "Retrieve Helper Sequence",
            Self::BlastHelperSequence => "BLAST Helper Sequence",
        }
    }

    /// Compatibility alias for command-catalog call sites.
    pub fn title(self) -> &'static str {
        self.discoverability_title()
    }

    /// Short discoverability copy for command palettes, agent helpers, and MCP.
    pub fn discoverability_detail(self) -> &'static str {
        match self {
            Self::BenchCalculator => {
                "Open the project-independent calculator for mass, molarity, dilution and A260."
            }
            Self::ProteinExpressionHandoff => {
                "Inspect the shared read-only protein-expression report, unanswered requirements, CDS/tag evidence and explicit provider binding. Suggested commands are copy-only; no provider is selected automatically."
            }
            Self::RnaReadPanel => {
                "Prepare or extend a multi-locus RNA-read reference panel from loaded annotations. Review source identities and transcript selection; save a new immutable panel without screening reads."
            }
            Self::SplicingExpert => {
                "Open/focus/close the Splicing Expert for explicit SEQ_ID FEATURE_ID. Inspect annotated isoforms, exon/junction evidence and primer/qPCR seeds. Closing retains project data; headless hosts only record the intent."
            }
            Self::GelImageEditor => {
                "Mark imported gel lanes and bands, confirm ladder sizes, and export measured results."
            }
            Self::TssView => {
                "Inspect the active annotated TSS DNA window, use --report REPORT_JSON to attach its bound score/evidence profile, or use --collection ID to open/focus/close up to 32 materialized TSS windows without active-viewer dependence. Argument-free close returns to Standard map; collection-close retains sequence records; report attachment does no rescoring."
            }
            Self::OpenSequence => "Open a FASTA, GenBank, EMBL, SnapGene, or XML sequence file.",
            Self::SequencePreview => {
                "Choose one local SnapGene, GenBank, or EMBL file to inspect without importing it into a project."
            }
            Self::RecentProject => {
                "Open one project from the GUI host's bounded recent-project list."
            }
            Self::TutorialProject => "Build and open one chapter from GENtle's tutorial catalog.",
            Self::TutorialGuide => {
                "Open one guided walkthrough or reference page from GENtle's tutorial catalog."
            }
            Self::Configuration => "Open or focus a specific global Configuration section.",
            Self::PreparedReferences => "Inspect prepared reference/helper genome installations.",
            Self::PrepareReferenceGenome => "Download/index the selected reference genome.",
            Self::RetrieveGenomeSequence => {
                "Extract a region or gene from a prepared reference genome."
            }
            Self::BlastGenomeSequence => "Run BLAST against prepared reference genome indices.",
            Self::ImportGenomeTrack => "Import BED/BigWig/VCF tracks onto anchored sequences.",
            Self::FeatureLocationEditor => {
                "Preview and apply exact simple feature-boundary edits with stale-state protection."
            }
            Self::SavedGenomicRegions => {
                "Save, inspect, recolour, and interchange assembly-bound genomic regions of interest."
            }
            Self::PcrDesign => "Paint-first pair-PCR specialist with queue and live geometry.",
            Self::SequencingConfirmation => {
                "Confirm an expected construct from reads or imported traces."
            }
            Self::AgentAssistant => {
                "Ask configured agent systems and run suggested shared-shell commands."
            }
            Self::PrepareHelperGenome => "Download/index the selected helper genome.",
            Self::RetrieveHelperSequence => "Extract sequence from a prepared helper genome.",
            Self::BlastHelperSequence => "Run BLAST against prepared helper genome indices.",
        }
    }

    /// Compatibility alias for command-catalog call sites.
    pub fn detail(self) -> &'static str {
        self.discoverability_detail()
    }

    /// Search keywords shared across UI-intent discoverability surfaces.
    pub fn discoverability_keywords(self) -> &'static str {
        match self {
            Self::BenchCalculator => {
                "bench calculator mass amount molecules molarity dilution absorbance A260"
            }
            Self::ProteinExpressionHandoff => {
                "synthetic biology protein expression handoff yield chassis vector tag provider readiness"
            }
            Self::RnaReadPanel => {
                "rna fastq nanopore isoforms transcripts multi-gene panel prepare extend"
            }
            Self::SplicingExpert => {
                "splicing isoform transcript exon junction primer pair qpcr assay evidence"
            }
            Self::GelImageEditor => "gel image agarose western SDS ladder band sizing bp kDa",
            Self::TssView => {
                "tss transcript starts collection promoter regulatory cutrun chromatin motif profile report annotated sequence viewer Transkriptionsstartstellen"
            }
            Self::OpenSequence => "open sequence import file fasta genbank snapgene embl xml",
            Self::SequencePreview => "preview sequence file read-only map features dna genbank snapgene embl",
            Self::RecentProject => "open recent previous saved project continue",
            Self::TutorialProject => "open tutorial example demo chapter project",
            Self::TutorialGuide => "open tutorial guide walkthrough reference learn help",
            Self::Configuration => {
                "configuration settings preferences tools agents arrays graphics language"
            }
            Self::PreparedReferences => "genome prepared references helpers inspector",
            Self::PrepareReferenceGenome => "genome prepare reference",
            Self::RetrieveGenomeSequence => "genome retrieve extract anchor region gene",
            Self::BlastGenomeSequence => "genome blast reference",
            Self::ImportGenomeTrack => "genome track tracks bed bigwig vcf import anchored",
            Self::FeatureLocationEditor => {
                "feature annotation location boundary start end edit preview"
            }
            Self::SavedGenomicRegions => {
                "regions roi genomic saved set bed export import assembly coordinates colour"
            }
            Self::PcrDesign => "pcr primer pair roi paint queue designer",
            Self::SequencingConfirmation => {
                "sequencing confirmation sanger construct reads trace junction"
            }
            Self::AgentAssistant => "agent assistant chat automation support",
            Self::PrepareHelperGenome => "helper genome prepare",
            Self::RetrieveHelperSequence => "helper genome retrieve extract sequence",
            Self::BlastHelperSequence => "helper genome blast",
        }
    }

    /// Compatibility alias for command-catalog call sites.
    pub fn keywords(self) -> &'static str {
        self.discoverability_keywords()
    }

    /// Primary GUI location: application menu or a named, context-only viewer.
    pub fn menu_path(self) -> &'static str {
        match self {
            Self::BenchCalculator | Self::ProteinExpressionHandoff => "Services",
            Self::RnaReadPanel => "Genome",
            Self::OpenSequence
            | Self::SequencePreview
            | Self::RecentProject
            | Self::TutorialProject
            | Self::AgentAssistant => "File",
            Self::TutorialGuide => "Help",
            Self::Configuration => "Settings",
            Self::FeatureLocationEditor => "Edit",
            Self::TssView | Self::SplicingExpert => "DNA viewer",
            Self::PcrDesign | Self::SequencingConfirmation | Self::GelImageEditor => "Patterns",
            Self::PreparedReferences
            | Self::PrepareReferenceGenome
            | Self::RetrieveGenomeSequence
            | Self::BlastGenomeSequence
            | Self::ImportGenomeTrack
            | Self::SavedGenomicRegions
            | Self::PrepareHelperGenome
            | Self::RetrieveHelperSequence
            | Self::BlastHelperSequence => "Genome",
        }
    }

    /// Stable action names accepted for this target.
    pub fn actions(self) -> &'static [&'static str] {
        match self {
            Self::OpenSequence => &UI_INTENT_FILE_PICKER_ACTION_NAMES,
            Self::SequencePreview
            | Self::RecentProject
            | Self::TutorialProject
            | Self::TutorialGuide => &UI_INTENT_OPEN_ACTION_NAMES,
            Self::Configuration
            | Self::GelImageEditor
            | Self::TssView
            | Self::SplicingExpert
            | Self::BenchCalculator
            | Self::ProteinExpressionHandoff
            | Self::RnaReadPanel => &UI_INTENT_ACTION_NAMES,
            Self::PreparedReferences
            | Self::PrepareReferenceGenome
            | Self::RetrieveGenomeSequence
            | Self::BlastGenomeSequence
            | Self::ImportGenomeTrack
            | Self::FeatureLocationEditor
            | Self::SavedGenomicRegions
            | Self::PcrDesign
            | Self::SequencingConfirmation
            | Self::AgentAssistant
            | Self::PrepareHelperGenome
            | Self::RetrieveHelperSequence
            | Self::BlastHelperSequence => &UI_INTENT_ACTION_NAMES,
        }
    }

    /// Stable optional arguments accepted by the target's discoverability contract.
    pub fn optional_arguments(self) -> &'static [&'static str] {
        match self {
            Self::BenchCalculator | Self::ProteinExpressionHandoff | Self::RnaReadPanel => {
                &UI_INTENT_OPTIONAL_ARGUMENTS_NONE
            }
            Self::SplicingExpert => &UI_INTENT_OPTIONAL_ARGUMENTS_NONE,
            Self::TssView => &UI_INTENT_OPTIONAL_ARGUMENTS_TSS,
            Self::PreparedReferences => &UI_INTENT_OPTIONAL_ARGUMENTS_PREPARED_REFERENCES,
            Self::Configuration => &UI_INTENT_OPTIONAL_ARGUMENTS_CONFIGURATION,
            Self::RecentProject
            | Self::SequencePreview
            | Self::TutorialProject
            | Self::TutorialGuide
            | Self::GelImageEditor => &UI_INTENT_OPTIONAL_ARGUMENTS_NONE,
            Self::FeatureLocationEditor | Self::SavedGenomicRegions => {
                &UI_INTENT_OPTIONAL_ARGUMENTS_NONE
            }
            _ => &UI_INTENT_OPTIONAL_ARGUMENTS_DEFAULT,
        }
    }

    /// Structured argument contract accepted by this target.
    pub fn arguments(self) -> &'static [UiIntentArgument] {
        match self {
            Self::BenchCalculator
            | Self::ProteinExpressionHandoff
            | Self::RnaReadPanel
            | Self::SequencePreview => &UI_INTENT_ARGUMENTS_NONE,
            Self::SplicingExpert => &UI_INTENT_ARGUMENTS_SPLICING,
            Self::TssView => &UI_INTENT_ARGUMENTS_TSS,
            Self::PreparedReferences => &UI_INTENT_ARGUMENTS_PREPARED_REFERENCES,
            Self::RecentProject | Self::TutorialProject => {
                &UI_INTENT_ARGUMENTS_RECENT_OR_CHAPTER_ID
            }
            Self::TutorialGuide => &UI_INTENT_ARGUMENTS_TUTORIAL_ID,
            Self::Configuration => &UI_INTENT_ARGUMENTS_CONFIGURATION,
            Self::FeatureLocationEditor | Self::SavedGenomicRegions | Self::GelImageEditor => {
                &UI_INTENT_ARGUMENTS_NONE
            }
            Self::OpenSequence
            | Self::PrepareReferenceGenome
            | Self::RetrieveGenomeSequence
            | Self::BlastGenomeSequence
            | Self::ImportGenomeTrack
            | Self::PcrDesign
            | Self::SequencingConfirmation
            | Self::AgentAssistant
            | Self::PrepareHelperGenome
            | Self::RetrieveHelperSequence
            | Self::BlastHelperSequence => &UI_INTENT_ARGUMENTS_DEFAULT,
        }
    }

    /// Structured discoverability row consumed by shell/MCP/GUI surfaces.
    pub fn catalog_row(self) -> UiIntentTargetCatalogRow {
        UiIntentTargetCatalogRow {
            target: self.as_str(),
            title: self.discoverability_title(),
            detail: self.discoverability_detail(),
            keywords: self.discoverability_keywords(),
            menu_path: self.menu_path(),
            actions: self.actions(),
            optional_arguments: self.optional_arguments(),
            arguments: self.arguments(),
        }
    }
}

/// Shared UI-intent catalog used by shell, MCP, and GUI discoverability layers.
pub fn ui_intent_target_catalog() -> Vec<UiIntentTargetCatalogRow> {
    UiIntentTarget::all()
        .iter()
        .copied()
        .map(UiIntentTarget::catalog_row)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::{BTreeMap, BTreeSet};

    const TARGET_ALIAS_CASES: &[(&str, UiIntentTarget)] = &[
        ("bench-calculator", UiIntentTarget::BenchCalculator),
        ("bench_calculator", UiIntentTarget::BenchCalculator),
        ("rna-read-panel", UiIntentTarget::RnaReadPanel),
        ("rna_read_panel", UiIntentTarget::RnaReadPanel),
        (
            "protein-expression-handoff",
            UiIntentTarget::ProteinExpressionHandoff,
        ),
        (
            "protein_expression_handoff",
            UiIntentTarget::ProteinExpressionHandoff,
        ),
        ("open-sequence", UiIntentTarget::OpenSequence),
        ("sequence-preview", UiIntentTarget::SequencePreview),
        ("splicing-expert", UiIntentTarget::SplicingExpert),
        ("splicing_expert", UiIntentTarget::SplicingExpert),
        ("open_sequence", UiIntentTarget::OpenSequence),
        ("sequence-file", UiIntentTarget::OpenSequence),
        ("sequence_file", UiIntentTarget::OpenSequence),
        ("recent-project", UiIntentTarget::RecentProject),
        ("previous_project", UiIntentTarget::RecentProject),
        ("tutorial-project", UiIntentTarget::TutorialProject),
        ("tutorial", UiIntentTarget::TutorialProject),
        ("tutorial-guide", UiIntentTarget::TutorialGuide),
        ("tutorial_guide", UiIntentTarget::TutorialGuide),
        ("tutorial-doc", UiIntentTarget::TutorialGuide),
        ("tutorial_doc", UiIntentTarget::TutorialGuide),
        ("configuration", UiIntentTarget::Configuration),
        ("settings", UiIntentTarget::Configuration),
        ("prepared-references", UiIntentTarget::PreparedReferences),
        ("prepared_references", UiIntentTarget::PreparedReferences),
        ("prepared", UiIntentTarget::PreparedReferences),
        (
            "prepare-reference-genome",
            UiIntentTarget::PrepareReferenceGenome,
        ),
        (
            "prepare_reference_genome",
            UiIntentTarget::PrepareReferenceGenome,
        ),
        ("prepare-genome", UiIntentTarget::PrepareReferenceGenome),
        ("prepare_genome", UiIntentTarget::PrepareReferenceGenome),
        (
            "retrieve-genome-sequence",
            UiIntentTarget::RetrieveGenomeSequence,
        ),
        (
            "retrieve_genome_sequence",
            UiIntentTarget::RetrieveGenomeSequence,
        ),
        ("retrieve-genome", UiIntentTarget::RetrieveGenomeSequence),
        ("retrieve_genome", UiIntentTarget::RetrieveGenomeSequence),
        ("blast-genome-sequence", UiIntentTarget::BlastGenomeSequence),
        ("blast_genome_sequence", UiIntentTarget::BlastGenomeSequence),
        ("blast-genome", UiIntentTarget::BlastGenomeSequence),
        ("blast_genome", UiIntentTarget::BlastGenomeSequence),
        ("import-genome-track", UiIntentTarget::ImportGenomeTrack),
        ("import_genome_track", UiIntentTarget::ImportGenomeTrack),
        ("genome-track", UiIntentTarget::ImportGenomeTrack),
        ("tracks-import", UiIntentTarget::ImportGenomeTrack),
        (
            "feature-location-editor",
            UiIntentTarget::FeatureLocationEditor,
        ),
        (
            "feature_location_editor",
            UiIntentTarget::FeatureLocationEditor,
        ),
        (
            "edit-feature-location",
            UiIntentTarget::FeatureLocationEditor,
        ),
        (
            "edit_feature_location",
            UiIntentTarget::FeatureLocationEditor,
        ),
        ("saved-genomic-regions", UiIntentTarget::SavedGenomicRegions),
        ("saved_genomic_regions", UiIntentTarget::SavedGenomicRegions),
        ("genomic-regions", UiIntentTarget::SavedGenomicRegions),
        ("genomic_regions", UiIntentTarget::SavedGenomicRegions),
        ("regions", UiIntentTarget::SavedGenomicRegions),
        ("pcr-design", UiIntentTarget::PcrDesign),
        ("pcr_design", UiIntentTarget::PcrDesign),
        ("pcr", UiIntentTarget::PcrDesign),
        ("pcr-designer", UiIntentTarget::PcrDesign),
        ("pcr_designer", UiIntentTarget::PcrDesign),
        (
            "sequencing-confirmation",
            UiIntentTarget::SequencingConfirmation,
        ),
        (
            "sequencing_confirmation",
            UiIntentTarget::SequencingConfirmation,
        ),
        ("seq-confirm", UiIntentTarget::SequencingConfirmation),
        ("seq_confirm", UiIntentTarget::SequencingConfirmation),
        (
            "sequence-confirmation",
            UiIntentTarget::SequencingConfirmation,
        ),
        ("agent-assistant", UiIntentTarget::AgentAssistant),
        ("agent_assistant", UiIntentTarget::AgentAssistant),
        ("agent", UiIntentTarget::AgentAssistant),
        ("prepare-helper-genome", UiIntentTarget::PrepareHelperGenome),
        ("prepare_helper_genome", UiIntentTarget::PrepareHelperGenome),
        ("prepare-helper", UiIntentTarget::PrepareHelperGenome),
        ("prepare_helper", UiIntentTarget::PrepareHelperGenome),
        (
            "retrieve-helper-sequence",
            UiIntentTarget::RetrieveHelperSequence,
        ),
        (
            "retrieve_helper_sequence",
            UiIntentTarget::RetrieveHelperSequence,
        ),
        ("retrieve-helper", UiIntentTarget::RetrieveHelperSequence),
        ("retrieve_helper", UiIntentTarget::RetrieveHelperSequence),
        ("blast-helper-sequence", UiIntentTarget::BlastHelperSequence),
        ("blast_helper_sequence", UiIntentTarget::BlastHelperSequence),
        ("blast-helper", UiIntentTarget::BlastHelperSequence),
        ("blast_helper", UiIntentTarget::BlastHelperSequence),
    ];

    const ACTION_ALIAS_CASES: &[(&str, UiIntentAction)] = &[
        ("open", UiIntentAction::Open),
        ("show", UiIntentAction::Open),
        ("launch", UiIntentAction::Open),
        ("focus", UiIntentAction::Focus),
        ("activate", UiIntentAction::Focus),
        ("raise", UiIntentAction::Focus),
        ("close", UiIntentAction::Close),
        ("hide", UiIntentAction::Close),
        ("dismiss", UiIntentAction::Close),
    ];

    fn assert_exhaustive_target_match(target: UiIntentTarget) {
        match target {
            UiIntentTarget::BenchCalculator
            | UiIntentTarget::ProteinExpressionHandoff
            | UiIntentTarget::RnaReadPanel
            | UiIntentTarget::GelImageEditor
            | UiIntentTarget::TssView
            | UiIntentTarget::SplicingExpert
            | UiIntentTarget::OpenSequence
            | UiIntentTarget::SequencePreview
            | UiIntentTarget::RecentProject
            | UiIntentTarget::TutorialProject
            | UiIntentTarget::TutorialGuide
            | UiIntentTarget::Configuration
            | UiIntentTarget::PreparedReferences
            | UiIntentTarget::PrepareReferenceGenome
            | UiIntentTarget::RetrieveGenomeSequence
            | UiIntentTarget::BlastGenomeSequence
            | UiIntentTarget::ImportGenomeTrack
            | UiIntentTarget::FeatureLocationEditor
            | UiIntentTarget::SavedGenomicRegions
            | UiIntentTarget::PcrDesign
            | UiIntentTarget::SequencingConfirmation
            | UiIntentTarget::AgentAssistant
            | UiIntentTarget::PrepareHelperGenome
            | UiIntentTarget::RetrieveHelperSequence
            | UiIntentTarget::BlastHelperSequence => {}
        }
    }

    #[test]
    fn ui_intent_targets_round_trip_from_all() {
        assert_eq!(UiIntentTarget::all().len(), UiIntentTarget::COUNT);
        let mut seen = BTreeSet::new();
        for target in UiIntentTarget::all() {
            assert_exhaustive_target_match(*target);
            assert!(
                seen.insert(target.as_str()),
                "duplicate target spelling {}",
                target.as_str()
            );
            assert_eq!(UiIntentTarget::parse(target.as_str()), Some(*target));
        }
    }

    #[test]
    fn ui_intent_targets_match_explicit_variant_list() {
        let expected = [
            UiIntentTarget::OpenSequence,
            UiIntentTarget::SequencePreview,
            UiIntentTarget::RecentProject,
            UiIntentTarget::TutorialProject,
            UiIntentTarget::TutorialGuide,
            UiIntentTarget::Configuration,
            UiIntentTarget::PreparedReferences,
            UiIntentTarget::PrepareReferenceGenome,
            UiIntentTarget::RetrieveGenomeSequence,
            UiIntentTarget::BlastGenomeSequence,
            UiIntentTarget::ImportGenomeTrack,
            UiIntentTarget::FeatureLocationEditor,
            UiIntentTarget::SavedGenomicRegions,
            UiIntentTarget::PcrDesign,
            UiIntentTarget::SequencingConfirmation,
            UiIntentTarget::AgentAssistant,
            UiIntentTarget::PrepareHelperGenome,
            UiIntentTarget::RetrieveHelperSequence,
            UiIntentTarget::BlastHelperSequence,
            UiIntentTarget::GelImageEditor,
            UiIntentTarget::TssView,
            UiIntentTarget::SplicingExpert,
            UiIntentTarget::ProteinExpressionHandoff,
            UiIntentTarget::RnaReadPanel,
            UiIntentTarget::BenchCalculator,
        ];
        assert_eq!(UiIntentTarget::COUNT, expected.len());
        assert_eq!(UiIntentTarget::all(), expected.as_slice());
    }

    #[test]
    fn ui_intent_target_aliases_are_unique() {
        let mut aliases = BTreeMap::new();
        for (alias, expected) in TARGET_ALIAS_CASES {
            let parsed = UiIntentTarget::parse(alias)
                .unwrap_or_else(|| panic!("alias {alias} did not parse"));
            assert_eq!(parsed, *expected, "alias {alias} parsed unexpectedly");
            if let Some(previous) = aliases.insert(*alias, parsed) {
                panic!("alias {alias} maps to both {previous:?} and {parsed:?}");
            }
        }
    }

    #[test]
    fn ui_intent_actions_round_trip_and_aliases_are_unique() {
        assert_eq!(
            UiIntentAction::parse(UiIntentAction::Open.as_str()),
            Some(UiIntentAction::Open)
        );
        assert_eq!(
            UiIntentAction::parse(UiIntentAction::Focus.as_str()),
            Some(UiIntentAction::Focus)
        );
        assert_eq!(
            UiIntentAction::parse(UiIntentAction::Close.as_str()),
            Some(UiIntentAction::Close)
        );
        let mut aliases = BTreeMap::new();
        for (alias, expected) in ACTION_ALIAS_CASES {
            let parsed = UiIntentAction::parse(alias)
                .unwrap_or_else(|| panic!("action alias {alias} did not parse"));
            assert_eq!(
                parsed, *expected,
                "action alias {alias} parsed unexpectedly"
            );
            if let Some(previous) = aliases.insert(*alias, parsed) {
                panic!("action alias {alias} maps to both {previous:?} and {parsed:?}");
            }
        }
    }

    #[test]
    fn ui_intent_catalog_rows_are_complete() {
        let known_menus = BTreeSet::from([
            "Edit", "File", "Genome", "Help", "Patterns", "Services", "Settings",
        ]);
        for target in UiIntentTarget::all() {
            let row = target.catalog_row();
            assert!(!row.title.trim().is_empty());
            assert!(!row.detail.trim().is_empty());
            assert!(!row.keywords.trim().is_empty());
            if *target == UiIntentTarget::SplicingExpert {
                assert_eq!(row.menu_path, "DNA viewer");
                assert_eq!(row.actions, ["open", "focus", "close"]);
                assert_eq!(row.arguments.len(), 2);
                assert!(row.arguments.iter().all(|argument| argument.required));
                assert_eq!(row.arguments[0].name, "seq_id");
                assert_eq!(row.arguments[1].name, "feature_id");
            } else if *target == UiIntentTarget::TssView {
                // A display-mode transition lives in the DNA toolbar, not a new global menu.
                assert_eq!(row.menu_path, "DNA viewer");
                assert_eq!(row.actions, ["open", "focus", "close"]);
                assert_eq!(
                    row.arguments
                        .iter()
                        .map(|argument| (argument.name, argument.required))
                        .collect::<Vec<_>>(),
                    vec![
                        ("collection_id", false),
                        ("report_path", false),
                        ("matrix_ids", false),
                    ]
                );
            } else {
                assert!(
                    known_menus.contains(row.menu_path),
                    "unexpected menu path {}",
                    row.menu_path
                );
            }
            assert!(!row.actions.is_empty());
            for action in row.actions {
                assert!(
                    UiIntentAction::parse(action).is_some(),
                    "unknown action {action}"
                );
            }
            let optional_names = row
                .optional_arguments
                .iter()
                .copied()
                .collect::<BTreeSet<_>>();
            for argument in row.arguments {
                assert!(!argument.name.trim().is_empty());
                assert!(!argument.detail.trim().is_empty());
                assert_eq!(
                    optional_names.contains(argument.name),
                    !argument.required,
                    "optional argument compatibility metadata disagrees for {}.{}",
                    row.target,
                    argument.name
                );
            }
        }
    }

    #[test]
    fn configuration_sections_round_trip() {
        for section in UiConfigurationSection::all() {
            assert_eq!(
                UiConfigurationSection::parse(section.as_str()),
                Some(*section)
            );
            assert!(!section.title().trim().is_empty());
            assert!(!section.detail().trim().is_empty());
        }
        assert_eq!(
            UiConfigurationSection::parse("providers"),
            Some(UiConfigurationSection::AgentSystems)
        );
        assert_eq!(
            UiConfigurationSection::parse("arrays"),
            Some(UiConfigurationSection::Microarrays)
        );
    }
}
