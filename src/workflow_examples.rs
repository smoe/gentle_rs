//! Curated workflow example payloads and templates.

mod agent_parity;
pub use agent_parity::{
    TutorialAgentParityCheck, TutorialAgentParityFinding, TutorialAgentParitySummary,
    check_tutorial_agent_parity,
};

use crate::engine::{
    Engine, GentleEngine, Operation, OperationProgress, ProjectState, Workflow,
    protocol::{FactComparison, FactExpression},
};
use crate::tutorial_gui_semantics::{
    TutorialGuiInteractionKind, tutorial_gui_control, validate_replacement_text,
};
use gentle_protocol::FeatureExpertTarget;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::{
    borrow::Cow,
    collections::{BTreeMap, HashMap, HashSet},
    env, fs,
    path::{Path, PathBuf},
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};
use tempfile::TempDir;

pub const WORKFLOW_EXAMPLE_SCHEMA: &str = "gentle.workflow_example.v1";
pub const DEFAULT_WORKFLOW_EXAMPLE_DIR: &str = "docs/examples/workflows";
pub const DEFAULT_WORKFLOW_SNIPPET_DIR: &str = "docs/examples/generated";
pub const ONLINE_EXAMPLE_TEST_ENV: &str = "GENTLE_TEST_ONLINE";
pub const SKIP_REMOTE_TESTS_ENV: &str = "GENTLE_SKIP_REMOTE_TESTS";
pub const TUTORIAL_CATALOG_SCHEMA: &str = "gentle.tutorial_catalog.v2";
pub const LEGACY_TUTORIAL_CATALOG_SCHEMA_V1: &str = "gentle.tutorial_catalog.v1";
pub const TUTORIAL_CATALOG_META_SCHEMA: &str = "gentle.tutorial_catalog_meta.v2";
pub const LEGACY_TUTORIAL_CATALOG_META_SCHEMA_V1: &str = "gentle.tutorial_catalog_meta.v1";
pub const TUTORIAL_SOURCE_SCHEMA: &str = "gentle.tutorial_source.v4";
pub const LEGACY_TUTORIAL_SOURCE_SCHEMA_V3: &str = "gentle.tutorial_source.v3";
pub const LEGACY_TUTORIAL_SOURCE_SCHEMA_V2: &str = "gentle.tutorial_source.v2";
pub const TUTORIAL_MANIFEST_SCHEMA: &str = "gentle.tutorial_manifest.v2";
pub const LEGACY_TUTORIAL_MANIFEST_SCHEMA_V1: &str = "gentle.tutorial_manifest.v1";
pub const TUTORIAL_GENERATION_REPORT_SCHEMA: &str = "gentle.tutorial_generation_report.v1";
pub const TUTORIAL_REVIEW_MANIFEST_SCHEMA: &str = "gentle.tutorial_review_manifest.v1";
pub const TUTORIAL_GUI_ACCEPTANCE_SCHEMA: &str = "gentle.tutorial_gui_acceptance.v1";
pub const TUTORIAL_AGENT_PARITY_SCHEMA: &str = "gentle.tutorial_agent_parity.v1";
pub const DEFAULT_TUTORIAL_CATALOG_PATH: &str = "docs/tutorial/catalog.json";
pub const DEFAULT_TUTORIAL_CATALOG_META_PATH: &str = "docs/tutorial/sources/catalog_meta.json";
pub const DEFAULT_TUTORIAL_SOURCE_DIR: &str = "docs/tutorial/sources";
pub const DEFAULT_TUTORIAL_MANIFEST_PATH: &str = "docs/tutorial/manifest.json";
pub const DEFAULT_TUTORIAL_OUTPUT_DIR: &str = "docs/tutorial/generated";
pub const DEFAULT_TUTORIAL_REVIEW_MANIFEST_PATH: &str = "docs/tutorial/review_manifest.json";
pub const TUTORIAL_CONFUSION_ISSUE_TEMPLATE_PATH: &str =
    ".github/ISSUE_TEMPLATE/tutorial-confusion.md";
pub const TUTORIAL_ARTIFACT_ISSUE_TEMPLATE_PATH: &str =
    ".github/ISSUE_TEMPLATE/tutorial-artifact-figure.md";
pub const TUTORIAL_EXECUTION_ISSUE_TEMPLATE_PATH: &str =
    ".github/ISSUE_TEMPLATE/tutorial-execution-failure.md";
const TUTORIAL_NAVIGATION_LINK_LIMIT: usize = 3;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialCatalogGeneratedRuntime {
    pub manifest_path: String,
    pub manifest_schema: String,
    pub generated_readme: String,
    pub generation_report: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialCatalogEntry {
    pub id: String,
    pub title: String,
    pub path: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_label: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_order: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_position: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub decimal_id: Option<String>,
    #[serde(rename = "type")]
    pub entry_type: String,
    pub status: String,
    pub source: String,
    #[serde(default)]
    pub audiences: Vec<String>,
    #[serde(default)]
    pub notes: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub estimated_minutes: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub difficulty: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub network: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub interfaces: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub starting_state: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub produces: Vec<String>,
    /// Tutorial ids that should normally be read or completed first.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub prerequisites: Vec<String>,
    /// Tutorial ids that form the most useful continuation of this page.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub next_steps: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub review_status: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub codex_reviewed_at: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub human_reviewed_at: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub human_reviewer: Option<String>,
    #[serde(default, skip_serializing_if = "is_false")]
    pub review_stale: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub review_stale_reason: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub review_issue_template: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub review_issue_template_path: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub graphics: Vec<TutorialGraphic>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cartoon_checkpoints: Vec<TutorialCartoonCheckpoint>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialCatalog {
    #[serde(default = "default_tutorial_catalog_schema")]
    pub schema: String,
    #[serde(default)]
    pub description: String,
    #[serde(default)]
    pub entry_page: String,
    pub generated_runtime: TutorialCatalogGeneratedRuntime,
    #[serde(default)]
    pub entries: Vec<TutorialCatalogEntry>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialCatalogMeta {
    #[serde(default = "default_tutorial_catalog_meta_schema")]
    pub schema: String,
    #[serde(default)]
    pub description: String,
    pub entry_page: String,
    pub generated_runtime: TutorialCatalogGeneratedRuntime,
    #[serde(default)]
    pub groups: Vec<TutorialGroupDefinition>,
    #[serde(default)]
    pub concepts: Vec<TutorialConcept>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialGroupDefinition {
    pub code: String,
    pub label: String,
    pub order: usize,
}

#[derive(Debug, Clone, Default)]
struct TutorialPlacement {
    group: Option<String>,
    group_label: Option<String>,
    group_order: Option<usize>,
    group_position: Option<usize>,
    decimal_id: Option<String>,
}

#[derive(Debug, Clone, Default)]
struct TutorialReviewProjection {
    status: String,
    codex_reviewed_at: Option<String>,
    human_reviewed_at: Option<String>,
    human_reviewer: Option<String>,
    stale: bool,
    stale_reason: Option<String>,
    issue_template: Option<String>,
    issue_template_path: Option<String>,
}

#[derive(Debug, Clone)]
struct TutorialReviewDependency {
    label: String,
    path: PathBuf,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialSourceCatalogSection {
    pub order: usize,
    pub path: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_position: Option<usize>,
    #[serde(rename = "type")]
    pub entry_type: String,
    pub status: String,
    pub source: String,
    #[serde(default)]
    pub audiences: Vec<String>,
    #[serde(default)]
    pub notes: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub estimated_minutes: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub difficulty: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub network: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub interfaces: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub starting_state: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub produces: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub prerequisites: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub next_steps: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialSourceGeneratedChapterSection {
    pub order: usize,
    pub example_id: String,
    pub tier: TutorialTier,
    #[serde(default)]
    pub guide_path: Option<String>,
    #[serde(default)]
    pub summary: String,
    #[serde(default)]
    pub narrative: String,
    #[serde(default)]
    pub use_cases: Vec<String>,
    #[serde(default)]
    pub gui_steps: Vec<String>,
    /// Optional short, human-written headings for the corresponding GUI steps.
    /// Missing headings are derived without truncating prose into an ellipsis.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub step_titles: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cli_steps: Vec<String>,
    /// Natural-language examples for the in-app Agent Assistant. These are
    /// displayed for review and are never executed by tutorial generation.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub agent_steps: Vec<String>,
    /// Whether generated prose should advertise the canonical workflow through
    /// an outer-agent replay. `None` preserves the default for ordinary
    /// executable tutorials; `Some(false)` is an explicit editorial opt-out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub outer_agent_replay: Option<bool>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub step_expectations: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub step_rationales: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub prerequisites: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub local_execution_note: Option<String>,
    #[serde(default)]
    pub learning_objectives: Vec<String>,
    #[serde(default)]
    pub concepts: Vec<String>,
    #[serde(default)]
    pub parameter_notes: Vec<TutorialParameterNote>,
    #[serde(default)]
    pub follow_up_commands: Vec<String>,
    #[serde(default)]
    pub retain_outputs: Vec<String>,
    #[serde(default)]
    pub checkpoints: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub graphics: Vec<TutorialGraphic>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gui_acceptance: Option<TutorialGuiAcceptance>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TutorialGuiAcceptance {
    pub schema: String,
    pub profile: TutorialGuiAcceptanceProfile,
    pub network: TutorialGuiNetworkPolicy,
    /// A view-only contract proves navigation and interpretation without
    /// claiming that opening or inspecting a workspace changed project state.
    #[serde(default, skip_serializing_if = "is_false")]
    pub view_only: bool,
    pub starter: TutorialGuiProjectReference,
    pub oracle: TutorialGuiProjectReference,
    pub completion_condition: FactExpression,
    pub steps: Vec<TutorialGuiAcceptanceStep>,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub enum TutorialGuiAcceptanceProfile {
    Smoke,
    OfflineCore,
    Full,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum TutorialGuiNetworkPolicy {
    Offline,
    OnlineAllowed,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TutorialGuiProjectReference {
    pub example_id: String,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub seq_id_map: BTreeMap<String, String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TutorialGuiAcceptanceStep {
    pub id: String,
    pub prose_step: usize,
    pub window: String,
    pub target: String,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub subject: BTreeMap<String, String>,
    pub interaction: TutorialGuiInteraction,
    pub timeout_class: TutorialGuiTimeoutClass,
    /// Whether the ordinary GUI action persists any project state, including
    /// auxiliary GUI metadata that makes the project dirty.
    pub persists_project_state: bool,
    /// Whether the step establishes an engine-owned scientific result and must
    /// therefore prove a before/after fact transition.
    pub scientific_effect: bool,
    #[serde(default, skip_serializing_if = "is_false")]
    pub allow_preexisting: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub before: Option<FactExpression>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub after: Option<FactExpression>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub verifiers: Vec<TutorialGuiVerifier>,
    pub evidence: TutorialGuiEvidencePolicy,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum TutorialGuiInteraction {
    Click,
    RightClick,
    DoubleClick,
    /// Select the complete existing value before typing the supplied text.
    ReplaceText {
        text: String,
    },
    SetCheckbox {
        selected: bool,
    },
    SelectTab,
    PressKey {
        key: String,
    },
    Scroll {
        direction: TutorialGuiScrollDirection,
        clicks: usize,
    },
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum TutorialGuiScrollDirection {
    Up,
    Down,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum TutorialGuiTimeoutClass {
    Instant,
    Interactive,
    Compute,
    Io,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum TutorialGuiVerifier {
    /// Exact visible DNA-window multiset, one subject-bound window per sequence.
    /// This is visual evidence, not proof of sequence or collection contents.
    DnaWindows {
        seq_ids: Vec<String>,
    },
    Facts {
        expression: FactExpression,
    },
    ExpectedEffects {
        capability_id: String,
        #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
        args: BTreeMap<String, String>,
    },
    Report {
        report_id: String,
        schema: String,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        required_fields: Vec<String>,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        assertions: Vec<TutorialGuiReportAssertion>,
    },
    Artifact {
        path: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        sha256: Option<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        schema: Option<String>,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        required_attributes: Vec<String>,
    },
    State {
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        seq_ids: Vec<String>,
        /// Compare bases, topology, end geometry and annotations to the isolated oracle.
        #[serde(default, skip_serializing_if = "is_false")]
        compare_with_oracle: bool,
    },
    VisibleClaim {
        semantic_id: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        visible: Option<bool>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        enabled: Option<bool>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        selected: Option<bool>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        outcome_role: Option<String>,
    },
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum TutorialGuiReportAssertion {
    /// Assert one scalar/container field by equality, numeric comparison, or
    /// non-empty status. Multiple predicates on one field are conjunctive.
    Value {
        path: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        equals: Option<serde_json::Value>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        compare: Option<FactComparison>,
        #[serde(default, skip_serializing_if = "is_false")]
        non_empty: bool,
    },
    /// Compare two numeric fields from the same report.
    Relation {
        left_path: String,
        op: String,
        right_path: String,
    },
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TutorialGuiEvidencePolicy {
    pub screenshot: TutorialGuiEvidenceRequirement,
    pub snapshot: TutorialGuiEvidenceRequirement,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum TutorialGuiEvidenceRequirement {
    Required,
    Optional,
    Omitted,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialSourceUnit {
    #[serde(default = "default_tutorial_source_schema")]
    pub schema: String,
    pub id: String,
    pub title: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_position: Option<usize>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub graphics: Vec<TutorialGraphic>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cartoon_checkpoints: Vec<TutorialCartoonCheckpoint>,
    #[serde(default)]
    pub catalog: Option<TutorialSourceCatalogSection>,
    #[serde(default)]
    pub generated_chapter: Option<TutorialSourceGeneratedChapterSection>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub agent_parity: Option<TutorialAgentParityContract>,
}

/// Parser-level examples that bind tutorial prose to Agent Assistant commands.
///
/// These cases deliberately stop at GENtle's deterministic response boundary:
/// they do not invoke a language model, execute a command, or claim scientific
/// acceptance.  A model may phrase the surrounding explanation differently,
/// but the suggested command and its review policy remain testable here.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TutorialAgentParityContract {
    pub schema: String,
    pub cases: Vec<TutorialAgentParityCase>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TutorialAgentParityCase {
    pub id: String,
    pub command: String,
    pub execution: TutorialAgentExecutionIntent,
    /// Biological/project mutation declared by the author. The shared parser
    /// may conservatively classify additional commands as mutating.
    pub mutating: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub parser_payload: Option<TutorialAgentParserPayload>,
}

/// Bind a learner-created `@file` to a repository JSON template for parsing
/// only. Its JSON must occur in the guide; approval placeholders stay intact.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TutorialAgentParserPayload {
    pub file: String,
    pub template: String,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum TutorialAgentExecutionIntent {
    Ask,
    Auto,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialGraphic {
    pub kind: String,
    pub path: String,
    pub caption: String,
    pub illustrates_step: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub capture_date: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub regen_command: Option<String>,
}

/// A tutorial-level use of a molecular cartoon as an interface contract.
///
/// These rows do not raise a capability's maturity. They bind teaching prose
/// to an existing intent, protocol, report or navigation contract and retain
/// the scientific nonclaims that must remain visible to the learner.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct TutorialCartoonCheckpoint {
    pub id: String,
    pub role: TutorialCartoonRole,
    pub contract: String,
    pub learner_check: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub establishes: Vec<String>,
    pub nonclaims: Vec<String>,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum TutorialCartoonRole {
    DesiredTarget,
    OperationPlan,
    WorkflowNavigation,
    VerificationTarget,
}

impl TutorialCartoonRole {
    fn title(self) -> &'static str {
        match self {
            Self::DesiredTarget => "Desired target",
            Self::OperationPlan => "Operation plan",
            Self::WorkflowNavigation => "Workflow navigation",
            Self::VerificationTarget => "Verification target",
        }
    }
}

impl TutorialSourceCatalogSection {
    fn into_catalog_entry(
        self,
        id: String,
        title: String,
        placement: TutorialPlacement,
        review: TutorialReviewProjection,
        graphics: Vec<TutorialGraphic>,
        cartoon_checkpoints: Vec<TutorialCartoonCheckpoint>,
        generated_prerequisites: Vec<String>,
    ) -> TutorialCatalogEntry {
        let prerequisites = if self.prerequisites.is_empty() {
            generated_prerequisites
        } else {
            self.prerequisites
        };
        TutorialCatalogEntry {
            id,
            title,
            path: self.path,
            group: placement.group,
            group_label: placement.group_label,
            group_order: placement.group_order,
            group_position: placement.group_position,
            decimal_id: placement.decimal_id,
            entry_type: self.entry_type,
            status: self.status,
            source: self.source,
            audiences: self.audiences,
            notes: self.notes,
            estimated_minutes: self.estimated_minutes,
            difficulty: self.difficulty,
            network: self.network,
            interfaces: self.interfaces,
            starting_state: self.starting_state,
            produces: self.produces,
            prerequisites,
            next_steps: self.next_steps,
            review_status: Some(review.status),
            codex_reviewed_at: review.codex_reviewed_at,
            human_reviewed_at: review.human_reviewed_at,
            human_reviewer: review.human_reviewer,
            review_stale: review.stale,
            review_stale_reason: review.stale_reason,
            review_issue_template: review.issue_template,
            review_issue_template_path: review.issue_template_path,
            graphics,
            cartoon_checkpoints,
        }
    }
}

impl TutorialSourceGeneratedChapterSection {
    fn into_manifest_chapter(
        self,
        id: String,
        title: String,
        placement: TutorialPlacement,
        graphics: Vec<TutorialGraphic>,
        cartoon_checkpoints: Vec<TutorialCartoonCheckpoint>,
    ) -> TutorialChapter {
        TutorialChapter {
            id,
            order: self.order,
            title,
            group: placement.group,
            group_label: placement.group_label,
            group_order: placement.group_order,
            group_position: placement.group_position,
            decimal_id: placement.decimal_id,
            example_id: self.example_id,
            tier: self.tier,
            guide_path: self.guide_path,
            summary: self.summary,
            narrative: self.narrative,
            use_cases: self.use_cases,
            gui_steps: self.gui_steps,
            step_titles: self.step_titles,
            cli_steps: self.cli_steps,
            agent_steps: self.agent_steps,
            outer_agent_replay: self.outer_agent_replay,
            step_expectations: self.step_expectations,
            step_rationales: self.step_rationales,
            prerequisites: self.prerequisites,
            local_execution_note: self.local_execution_note,
            learning_objectives: self.learning_objectives,
            concepts: self.concepts,
            parameter_notes: self.parameter_notes,
            follow_up_commands: self.follow_up_commands,
            retain_outputs: self.retain_outputs,
            checkpoints: self.checkpoints,
            graphics,
            cartoon_checkpoints,
            gui_acceptance: self.gui_acceptance,
        }
    }
}

impl TutorialSourceUnit {
    fn into_catalog_entry(
        self,
        group_lookup: &HashMap<String, TutorialGroupDefinition>,
        review_by_id: &HashMap<String, TutorialReviewEntry>,
        review_today: Option<(i32, u32, u32)>,
        review_warn_after_months: u32,
        repo_root: &Path,
        source_path_by_id: &HashMap<String, PathBuf>,
    ) -> Result<Option<(usize, TutorialCatalogEntry)>, String> {
        let TutorialSourceUnit {
            id,
            title,
            group,
            group_position,
            graphics,
            cartoon_checkpoints,
            catalog,
            generated_chapter,
            ..
        } = self;
        let Some(catalog) = catalog else {
            return Ok(None);
        };
        let effective_group = catalog.group.as_deref().or(group.as_deref());
        let effective_group_position = catalog.group_position.or(group_position);
        let placement = tutorial_source_placement(
            &id,
            effective_group,
            effective_group_position,
            group_lookup,
        )?;
        let review = tutorial_review_projection(
            review_by_id.get(&id),
            review_today,
            review_warn_after_months,
            tutorial_review_dependency_stale_reason(
                review_by_id.get(&id),
                &tutorial_source_dependencies(
                    &id,
                    source_path_by_id.get(&id),
                    catalog.path.as_str(),
                    generated_chapter
                        .as_ref()
                        .map(|chapter| chapter.example_id.as_str()),
                    &graphics,
                    repo_root,
                ),
            )?,
        );
        Ok(Some({
            let order = catalog.order;
            let generated_prerequisites = generated_chapter
                .map(|chapter| chapter.prerequisites)
                .unwrap_or_default();
            let entry = catalog.into_catalog_entry(
                id,
                title,
                placement,
                review,
                graphics,
                cartoon_checkpoints,
                generated_prerequisites,
            );
            (order, entry)
        }))
    }

    fn into_manifest_chapter(
        self,
        group_lookup: &HashMap<String, TutorialGroupDefinition>,
    ) -> Result<Option<TutorialChapter>, String> {
        let TutorialSourceUnit {
            id,
            title,
            group,
            group_position,
            graphics,
            cartoon_checkpoints,
            catalog,
            generated_chapter,
            ..
        } = self;
        let effective_group = catalog
            .as_ref()
            .and_then(|catalog| catalog.group.as_deref())
            .or(group.as_deref());
        let effective_group_position = catalog
            .as_ref()
            .and_then(|catalog| catalog.group_position)
            .or(group_position);
        let placement = tutorial_source_placement(
            &id,
            effective_group,
            effective_group_position,
            group_lookup,
        )?;
        Ok(generated_chapter.map(|generated| {
            generated.into_manifest_chapter(id, title, placement, graphics, cartoon_checkpoints)
        }))
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialConcept {
    pub id: String,
    pub name: String,
    #[serde(default)]
    pub description: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialParameterNote {
    pub parameter: String,
    #[serde(default)]
    pub where_used: String,
    #[serde(default)]
    pub why_it_matters: String,
    #[serde(default)]
    pub how_to_derive: String,
    #[serde(default)]
    pub omit_when: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TutorialTier {
    Core,
    Advanced,
    Online,
}

impl TutorialTier {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Core => "core",
            Self::Advanced => "advanced",
            Self::Online => "online",
        }
    }

    pub fn should_execute(self, online_enabled: bool) -> bool {
        match self {
            Self::Core | Self::Advanced => true,
            Self::Online => online_enabled,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialChapter {
    pub id: String,
    pub order: usize,
    pub title: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_label: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_order: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_position: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub decimal_id: Option<String>,
    pub example_id: String,
    pub tier: TutorialTier,
    #[serde(default)]
    pub guide_path: Option<String>,
    #[serde(default)]
    pub summary: String,
    #[serde(default)]
    pub narrative: String,
    #[serde(default)]
    pub use_cases: Vec<String>,
    #[serde(default)]
    pub gui_steps: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub step_titles: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cli_steps: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub agent_steps: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub outer_agent_replay: Option<bool>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub step_expectations: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub step_rationales: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub prerequisites: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub local_execution_note: Option<String>,
    #[serde(default)]
    pub learning_objectives: Vec<String>,
    #[serde(default)]
    pub concepts: Vec<String>,
    #[serde(default)]
    pub parameter_notes: Vec<TutorialParameterNote>,
    #[serde(default)]
    pub follow_up_commands: Vec<String>,
    #[serde(default)]
    pub retain_outputs: Vec<String>,
    #[serde(default)]
    pub checkpoints: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub graphics: Vec<TutorialGraphic>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cartoon_checkpoints: Vec<TutorialCartoonCheckpoint>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gui_acceptance: Option<TutorialGuiAcceptance>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialManifest {
    #[serde(default = "default_tutorial_manifest_schema")]
    pub schema: String,
    #[serde(default)]
    pub description: String,
    #[serde(default)]
    pub concepts: Vec<TutorialConcept>,
    pub chapters: Vec<TutorialChapter>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialReviewManifest {
    #[serde(default = "default_tutorial_review_manifest_schema")]
    pub schema: String,
    #[serde(default = "default_tutorial_review_warn_after_months")]
    pub warn_after_months: u32,
    #[serde(default)]
    pub entries: Vec<TutorialReviewEntry>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialReviewEntry {
    pub tutorial_id: String,
    pub tutorial_kind: String,
    pub tutorial_status: String,
    #[serde(default)]
    pub replaced_by: Option<String>,
    #[serde(default)]
    pub codex_reviewed_at: Option<String>,
    #[serde(default)]
    pub human_reviewed_at: Option<String>,
    #[serde(default)]
    pub human_reviewer: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialGenerationChapter {
    pub id: String,
    pub order: usize,
    pub title: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_label: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_order: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_position: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub decimal_id: Option<String>,
    pub tier: String,
    pub example_id: String,
    pub example_source: String,
    pub concepts: Vec<String>,
    pub executed: bool,
    #[serde(default)]
    pub review_status: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub codex_reviewed_at: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub human_reviewed_at: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub human_reviewer: Option<String>,
    #[serde(default, skip_serializing_if = "is_false")]
    pub review_stale: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub review_stale_reason: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub review_issue_template: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub review_issue_template_path: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub graphics: Vec<TutorialGraphic>,
    pub retained_artifacts: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TutorialGenerationReport {
    #[serde(default = "default_tutorial_generation_report_schema")]
    pub schema: String,
    pub manifest: String,
    pub source_examples: String,
    pub chapter_count: usize,
    pub online_enabled: bool,
    pub generated_files: Vec<String>,
    pub file_checksums: BTreeMap<String, String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
    pub chapters: Vec<TutorialGenerationChapter>,
    /// Check-time diagnostics only; absent from generated tutorial artifacts.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub agent_parity: Option<TutorialAgentParitySummary>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[derive(Default)]
pub enum ExampleTestMode {
    #[default]
    Always,
    Skip,
    Online,
    /// Documentation-only generation; runtime checks need already-installed BLAST+.
    OptionalBlast,
}

impl ExampleTestMode {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Always => "always",
            Self::Skip => "skip",
            Self::Online => "online",
            Self::OptionalBlast => "optional_blast",
        }
    }

    pub fn should_run(self, online_enabled: bool) -> bool {
        match self {
            Self::Always => true,
            Self::Skip | Self::OptionalBlast => false,
            Self::Online => online_enabled,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WorkflowExample {
    #[serde(default = "default_example_schema")]
    pub schema: String,
    pub id: String,
    pub title: String,
    #[serde(default)]
    pub summary: String,
    #[serde(default)]
    pub test_mode: ExampleTestMode,
    #[serde(default)]
    pub required_files: Vec<String>,
    #[serde(default)]
    pub tags: Vec<String>,
    pub workflow: Workflow,
}

fn default_example_schema() -> String {
    WORKFLOW_EXAMPLE_SCHEMA.to_string()
}

fn default_tutorial_catalog_schema() -> String {
    TUTORIAL_CATALOG_SCHEMA.to_string()
}

fn default_tutorial_catalog_meta_schema() -> String {
    TUTORIAL_CATALOG_META_SCHEMA.to_string()
}

fn is_false(value: &bool) -> bool {
    !*value
}

fn default_tutorial_source_schema() -> String {
    TUTORIAL_SOURCE_SCHEMA.to_string()
}

fn is_supported_tutorial_source_schema(schema: &str) -> bool {
    matches!(
        schema,
        TUTORIAL_SOURCE_SCHEMA
            | LEGACY_TUTORIAL_SOURCE_SCHEMA_V3
            | LEGACY_TUTORIAL_SOURCE_SCHEMA_V2
    )
}

fn is_supported_tutorial_catalog_schema(schema: &str) -> bool {
    matches!(
        schema,
        TUTORIAL_CATALOG_SCHEMA | LEGACY_TUTORIAL_CATALOG_SCHEMA_V1
    )
}

fn is_supported_tutorial_catalog_meta_schema(schema: &str) -> bool {
    matches!(
        schema,
        TUTORIAL_CATALOG_META_SCHEMA | LEGACY_TUTORIAL_CATALOG_META_SCHEMA_V1
    )
}

fn is_supported_tutorial_manifest_schema(schema: &str) -> bool {
    matches!(
        schema,
        TUTORIAL_MANIFEST_SCHEMA | LEGACY_TUTORIAL_MANIFEST_SCHEMA_V1
    )
}

fn default_tutorial_manifest_schema() -> String {
    TUTORIAL_MANIFEST_SCHEMA.to_string()
}

fn default_tutorial_generation_report_schema() -> String {
    TUTORIAL_GENERATION_REPORT_SCHEMA.to_string()
}

fn default_tutorial_review_manifest_schema() -> String {
    TUTORIAL_REVIEW_MANIFEST_SCHEMA.to_string()
}

fn default_tutorial_review_warn_after_months() -> u32 {
    12
}

#[derive(Debug, Clone)]
pub struct LoadedWorkflowExample {
    pub path: PathBuf,
    pub example: WorkflowExample,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WorkflowExampleDocReport {
    pub source_dir: String,
    pub output_dir: String,
    pub example_count: usize,
    pub generated_files: Vec<String>,
}

fn display_path(path: &Path) -> String {
    path.to_string_lossy().replace('\\', "/")
}

fn markdown_file_stem(id: &str) -> String {
    id.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect()
}

fn parse_example(path: &Path) -> Result<WorkflowExample, String> {
    let raw = fs::read_to_string(path)
        .map_err(|e| format!("Could not read example '{}': {e}", display_path(path)))?;
    serde_json::from_str::<WorkflowExample>(&raw)
        .map_err(|e| format!("Could not parse example '{}': {e}", display_path(path)))
}

fn validate_example(path: &Path, example: &WorkflowExample) -> Result<(), String> {
    if example.schema != WORKFLOW_EXAMPLE_SCHEMA {
        return Err(format!(
            "Example '{}' uses unsupported schema '{}'; expected '{}'",
            display_path(path),
            example.schema,
            WORKFLOW_EXAMPLE_SCHEMA
        ));
    }
    if example.id.trim().is_empty() {
        return Err(format!("Example '{}' has empty id", display_path(path)));
    }
    if example.title.trim().is_empty() {
        return Err(format!("Example '{}' has empty title", display_path(path)));
    }
    if example.workflow.run_id.trim().is_empty() {
        return Err(format!(
            "Example '{}' has empty workflow.run_id",
            display_path(path)
        ));
    }
    if example.workflow.ops.is_empty() {
        return Err(format!(
            "Example '{}' has empty workflow.ops",
            display_path(path)
        ));
    }
    for required in &example.required_files {
        if required.trim().is_empty() {
            return Err(format!(
                "Example '{}' has blank entry in required_files",
                display_path(path)
            ));
        }
    }
    Ok(())
}

pub fn load_workflow_examples(source_dir: &Path) -> Result<Vec<LoadedWorkflowExample>, String> {
    let mut paths = vec![];
    for entry in fs::read_dir(source_dir)
        .map_err(|e| format!("Could not read '{}': {e}", display_path(source_dir)))?
    {
        let entry = entry.map_err(|e| format!("Could not read directory entry: {e}"))?;
        let path = entry.path();
        if !path.is_file() {
            continue;
        }
        if path
            .extension()
            .map(|ext| ext.eq_ignore_ascii_case("json"))
            .unwrap_or(false)
        {
            paths.push(path);
        }
    }
    paths.sort();
    if paths.is_empty() {
        return Err(format!(
            "No example JSON files found in '{}'",
            display_path(source_dir)
        ));
    }
    let mut seen_ids: HashSet<String> = HashSet::new();
    let mut loaded = vec![];
    for path in paths {
        let example = parse_example(&path)?;
        validate_example(&path, &example)?;
        if !seen_ids.insert(example.id.clone()) {
            return Err(format!(
                "Duplicate example id '{}' (found in '{}')",
                example.id,
                display_path(&path)
            ));
        }
        loaded.push(LoadedWorkflowExample { path, example });
    }
    Ok(loaded)
}

pub fn validate_example_required_files(
    example: &WorkflowExample,
    repo_root: &Path,
) -> Result<(), String> {
    for required in &example.required_files {
        let path = Path::new(required);
        let resolved = if path.is_absolute() {
            path.to_path_buf()
        } else {
            repo_root.join(path)
        };
        if !resolved.exists() {
            return Err(format!(
                "Required example file '{}' not found (example id '{}')",
                display_path(&resolved),
                example.id
            ));
        }
    }
    Ok(())
}

fn bool_env_enabled(key: &str) -> bool {
    let raw = env::var(key).unwrap_or_default();
    matches!(
        raw.trim().to_ascii_lowercase().as_str(),
        "1" | "true" | "yes" | "on"
    )
}

pub fn online_example_tests_enabled() -> bool {
    bool_env_enabled(ONLINE_EXAMPLE_TEST_ENV) && !bool_env_enabled(SKIP_REMOTE_TESTS_ENV)
}

pub fn run_example_workflow(example: &WorkflowExample) -> Result<(), String> {
    let temp = TempDir::new().map_err(|e| format!("Could not create temp directory: {e}"))?;
    run_example_workflow_in_dir(example, Path::new("."), temp.path())
}

fn check_optional_blast_runtime_with(
    mut probe: impl FnMut(&str) -> std::io::Result<bool>,
    run: impl FnOnce() -> Result<(), String>,
) -> Result<Option<String>, String> {
    let mut missing = Vec::new();
    for (key, default) in [
        (
            crate::genomes::MAKEBLASTDB_ENV_BIN,
            crate::genomes::DEFAULT_MAKEBLASTDB_BIN,
        ),
        (
            crate::genomes::BLASTDBCMD_ENV_BIN,
            crate::genomes::DEFAULT_BLASTDBCMD_BIN,
        ),
        (
            crate::genomes::BLASTN_ENV_BIN,
            crate::genomes::DEFAULT_BLASTN_BIN,
        ),
    ] {
        let executable = crate::tool_overrides::resolve_tool_executable(key, default);
        match probe(&executable) {
            Ok(true) => {}
            Ok(false) => {
                return Err(format!(
                    "BLAST+ tool '{executable}' failed its version check"
                ));
            }
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => missing.push(default),
            Err(error) => return Err(format!("Could not run BLAST+ tool '{executable}': {error}")),
        }
    }
    if !missing.is_empty() {
        return Ok(Some(format!(
            "Skipped optional BLAST+ runtime check: missing {}. No tools were installed; no BLAST acceptance is claimed.",
            missing.join(", ")
        )));
    }
    run()?;
    Ok(None)
}

fn probe_blast_tool(executable: &str) -> std::io::Result<bool> {
    Command::new(executable)
        .arg("-version")
        .output()
        .map(|output| output.status.success())
}

/// Executes one workflow example with path rewriting and returns the resulting
/// project state.
pub fn run_example_workflow_for_project_state(
    example: &WorkflowExample,
    repo_root: &Path,
    run_dir: &Path,
) -> Result<ProjectState, String> {
    let mut noop = |_p: OperationProgress| true;
    run_example_workflow_for_project_state_with_progress(example, repo_root, run_dir, &mut noop)
}

/// Executes one workflow example with path rewriting, streams shared engine
/// progress callbacks, and returns the resulting project state.
pub fn run_example_workflow_for_project_state_with_progress<F>(
    example: &WorkflowExample,
    repo_root: &Path,
    run_dir: &Path,
    on_progress: F,
) -> Result<ProjectState, String>
where
    F: FnMut(OperationProgress) -> bool,
{
    let rewritten = rewrite_example_paths_for_execution(example, repo_root, run_dir)?;
    let mut engine = GentleEngine::from_state(ProjectState::default());
    engine
        .apply_workflow_with_progress(rewritten.workflow, on_progress)
        .map_err(|e| format!("Workflow example '{}' failed: {e}", example.id))?;
    Ok(engine.state().clone())
}

fn parse_tutorial_manifest(manifest_path: &Path) -> Result<TutorialManifest, String> {
    let raw = fs::read_to_string(manifest_path).map_err(|e| {
        format!(
            "Could not read tutorial manifest '{}': {e}",
            display_path(manifest_path)
        )
    })?;
    serde_json::from_str::<TutorialManifest>(&raw).map_err(|e| {
        format!(
            "Could not parse tutorial manifest '{}': {e}",
            display_path(manifest_path)
        )
    })
}

fn parse_tutorial_review_manifest(manifest_path: &Path) -> Result<TutorialReviewManifest, String> {
    let raw = fs::read_to_string(manifest_path).map_err(|e| {
        format!(
            "Could not read tutorial review manifest '{}': {e}",
            display_path(manifest_path)
        )
    })?;
    serde_json::from_str::<TutorialReviewManifest>(&raw).map_err(|e| {
        format!(
            "Could not parse tutorial review manifest '{}': {e}",
            display_path(manifest_path)
        )
    })
}

fn parse_tutorial_catalog(catalog_path: &Path) -> Result<TutorialCatalog, String> {
    let raw = fs::read_to_string(catalog_path).map_err(|e| {
        format!(
            "Could not read tutorial catalog '{}': {e}",
            display_path(catalog_path)
        )
    })?;
    serde_json::from_str::<TutorialCatalog>(&raw).map_err(|e| {
        format!(
            "Could not parse tutorial catalog '{}': {e}",
            display_path(catalog_path)
        )
    })
}

fn parse_tutorial_catalog_meta(meta_path: &Path) -> Result<TutorialCatalogMeta, String> {
    let raw = fs::read_to_string(meta_path).map_err(|e| {
        format!(
            "Could not read tutorial catalog meta '{}': {e}",
            display_path(meta_path)
        )
    })?;
    serde_json::from_str::<TutorialCatalogMeta>(&raw).map_err(|e| {
        format!(
            "Could not parse tutorial catalog meta '{}': {e}",
            display_path(meta_path)
        )
    })
}

fn parse_tutorial_source_unit(path: &Path) -> Result<TutorialSourceUnit, String> {
    let raw = fs::read_to_string(path).map_err(|e| {
        format!(
            "Could not read tutorial source '{}': {e}",
            display_path(path)
        )
    })?;
    serde_json::from_str::<TutorialSourceUnit>(&raw).map_err(|e| {
        format!(
            "Could not parse tutorial source '{}': {e}",
            display_path(path)
        )
    })
}

fn validate_tutorial_groups(groups: &[TutorialGroupDefinition]) -> Result<(), String> {
    if groups.is_empty() {
        return Err("v2 catalog metadata must define at least one tutorial group".to_string());
    }
    let mut seen_codes = HashSet::new();
    let mut seen_orders = HashSet::new();
    for group in groups {
        if group.code.trim().is_empty() || group.label.trim().is_empty() || group.order == 0 {
            return Err("tutorial groups require non-empty code/label and order > 0".to_string());
        }
        if !seen_codes.insert(group.code.clone()) {
            return Err(format!("duplicate tutorial group code '{}'", group.code));
        }
        if !seen_orders.insert(group.order) {
            return Err(format!("duplicate tutorial group order '{}'", group.order));
        }
    }
    Ok(())
}

fn tutorial_group_lookup(
    groups: &[TutorialGroupDefinition],
) -> Result<HashMap<String, TutorialGroupDefinition>, String> {
    validate_tutorial_groups(groups)?;
    Ok(groups
        .iter()
        .cloned()
        .map(|group| (group.code.clone(), group))
        .collect())
}

fn tutorial_decimal_id(group_order: usize, group_position: usize) -> String {
    format!("{group_order:02}.{group_position:02}")
}

fn tutorial_source_placement(
    tutorial_id: &str,
    group_code: Option<&str>,
    group_position: Option<usize>,
    group_lookup: &HashMap<String, TutorialGroupDefinition>,
) -> Result<TutorialPlacement, String> {
    let Some(raw_group_code) = group_code.map(str::trim).filter(|value| !value.is_empty()) else {
        if group_position.is_some() {
            return Err(format!(
                "Tutorial source '{}' defines group_position without group",
                tutorial_id
            ));
        }
        return Ok(TutorialPlacement::default());
    };
    let group = group_lookup.get(raw_group_code).ok_or_else(|| {
        format!(
            "Tutorial source '{}' references unknown tutorial group '{}'",
            tutorial_id, raw_group_code
        )
    })?;
    let decimal_id = group_position.map(|position| tutorial_decimal_id(group.order, position));
    Ok(TutorialPlacement {
        group: Some(group.code.clone()),
        group_label: Some(group.label.clone()),
        group_order: Some(group.order),
        group_position,
        decimal_id,
    })
}

pub fn load_tutorial_catalog(catalog_path: &Path) -> Result<TutorialCatalog, String> {
    let catalog = parse_tutorial_catalog(catalog_path)?;
    if !is_supported_tutorial_catalog_schema(&catalog.schema) {
        return Err(format!(
            "Tutorial catalog '{}' uses unsupported schema '{}'; expected '{}' or '{}'",
            display_path(catalog_path),
            catalog.schema,
            TUTORIAL_CATALOG_SCHEMA,
            LEGACY_TUTORIAL_CATALOG_SCHEMA_V1
        ));
    }
    if catalog.entry_page.trim().is_empty() {
        return Err(format!(
            "Tutorial catalog '{}' has empty entry_page",
            display_path(catalog_path)
        ));
    }
    if catalog.generated_runtime.manifest_path.trim().is_empty()
        || catalog.generated_runtime.manifest_schema.trim().is_empty()
        || catalog.generated_runtime.generated_readme.trim().is_empty()
        || catalog
            .generated_runtime
            .generation_report
            .trim()
            .is_empty()
    {
        return Err(format!(
            "Tutorial catalog '{}' has incomplete generated_runtime fields",
            display_path(catalog_path)
        ));
    }
    if catalog.entries.is_empty() {
        return Err(format!(
            "Tutorial catalog '{}' has no entries",
            display_path(catalog_path)
        ));
    }
    let mut seen_ids: HashSet<String> = HashSet::new();
    for entry in &catalog.entries {
        if entry.id.trim().is_empty() {
            return Err(format!(
                "Tutorial catalog '{}' contains entry with empty id",
                display_path(catalog_path)
            ));
        }
        if entry.title.trim().is_empty() {
            return Err(format!(
                "Tutorial catalog entry '{}' has empty title",
                entry.id
            ));
        }
        if entry.path.trim().is_empty() {
            return Err(format!(
                "Tutorial catalog entry '{}' has empty path",
                entry.id
            ));
        }
        if entry.entry_type.trim().is_empty() {
            return Err(format!(
                "Tutorial catalog entry '{}' has empty type",
                entry.id
            ));
        }
        if entry.status.trim().is_empty() {
            return Err(format!(
                "Tutorial catalog entry '{}' has empty status",
                entry.id
            ));
        }
        if entry.source.trim().is_empty() {
            return Err(format!(
                "Tutorial catalog entry '{}' has empty source",
                entry.id
            ));
        }
        if !seen_ids.insert(entry.id.clone()) {
            return Err(format!(
                "Tutorial catalog '{}' has duplicate entry id '{}'",
                display_path(catalog_path),
                entry.id
            ));
        }
    }
    validate_tutorial_catalog_navigation(&catalog.entries, &seen_ids).map_err(|error| {
        format!(
            "Tutorial catalog '{}' navigation validation error: {error}",
            display_path(catalog_path)
        )
    })?;
    Ok(catalog)
}

fn validate_tutorial_catalog_navigation(
    entries: &[TutorialCatalogEntry],
    known_ids: &HashSet<String>,
) -> Result<(), String> {
    for entry in entries {
        for (field, targets) in [
            ("prerequisites", &entry.prerequisites),
            ("next_steps", &entry.next_steps),
        ] {
            if targets.len() > TUTORIAL_NAVIGATION_LINK_LIMIT {
                return Err(format!(
                    "tutorial '{}' has {} {field} links (maximum {})",
                    entry.id,
                    targets.len(),
                    TUTORIAL_NAVIGATION_LINK_LIMIT
                ));
            }
            let mut seen_targets = HashSet::new();
            for target in targets {
                if target.trim().is_empty() {
                    return Err(format!(
                        "tutorial '{}' contains a blank {field} link",
                        entry.id
                    ));
                }
                if target == &entry.id {
                    return Err(format!(
                        "tutorial '{}' cannot link to itself in {field}",
                        entry.id
                    ));
                }
                if !seen_targets.insert(target) {
                    return Err(format!(
                        "tutorial '{}' repeats '{}' in {field}",
                        entry.id, target
                    ));
                }
                if !known_ids.contains(target) {
                    return Err(format!(
                        "tutorial '{}' references unknown {field} tutorial '{}'",
                        entry.id, target
                    ));
                }
            }
        }
    }
    Ok(())
}

pub fn load_tutorial_catalog_meta(meta_path: &Path) -> Result<TutorialCatalogMeta, String> {
    let meta = parse_tutorial_catalog_meta(meta_path)?;
    if !is_supported_tutorial_catalog_meta_schema(&meta.schema) {
        return Err(format!(
            "Tutorial catalog meta '{}' uses unsupported schema '{}'; expected '{}' or '{}'",
            display_path(meta_path),
            meta.schema,
            TUTORIAL_CATALOG_META_SCHEMA,
            LEGACY_TUTORIAL_CATALOG_META_SCHEMA_V1
        ));
    }
    if meta.entry_page.trim().is_empty() {
        return Err(format!(
            "Tutorial catalog meta '{}' has empty entry_page",
            display_path(meta_path)
        ));
    }
    if meta.generated_runtime.manifest_path.trim().is_empty()
        || meta.generated_runtime.manifest_schema.trim().is_empty()
        || meta.generated_runtime.generated_readme.trim().is_empty()
        || meta.generated_runtime.generation_report.trim().is_empty()
    {
        return Err(format!(
            "Tutorial catalog meta '{}' has incomplete generated_runtime fields",
            display_path(meta_path)
        ));
    }
    if meta.schema == TUTORIAL_CATALOG_META_SCHEMA {
        validate_tutorial_groups(&meta.groups).map_err(|e| {
            format!(
                "Tutorial catalog meta '{}' group validation error: {e}",
                display_path(meta_path)
            )
        })?;
    }
    Ok(meta)
}

pub fn load_tutorial_source_units(source_dir: &Path) -> Result<Vec<TutorialSourceUnit>, String> {
    let entries = fs::read_dir(source_dir).map_err(|e| {
        format!(
            "Could not read tutorial source directory '{}': {e}",
            display_path(source_dir)
        )
    })?;
    let mut json_paths = entries
        .flatten()
        .map(|entry| entry.path())
        .filter(|path| {
            path.is_file()
                && path
                    .extension()
                    .and_then(|ext| ext.to_str())
                    .map(|ext| ext.eq_ignore_ascii_case("json"))
                    .unwrap_or(false)
                && path
                    .file_name()
                    .and_then(|name| name.to_str())
                    .map(|name| name != "catalog_meta.json")
                    .unwrap_or(true)
        })
        .collect::<Vec<_>>();
    json_paths.sort();
    if json_paths.is_empty() {
        return Err(format!(
            "Tutorial source directory '{}' has no source JSON files",
            display_path(source_dir)
        ));
    }
    let mut units = Vec::new();
    let mut seen_ids: HashSet<String> = HashSet::new();
    let mut seen_catalog_orders: HashSet<usize> = HashSet::new();
    let mut seen_chapter_orders: HashSet<usize> = HashSet::new();
    for path in json_paths {
        let unit = parse_tutorial_source_unit(&path)?;
        if !is_supported_tutorial_source_schema(&unit.schema) {
            return Err(format!(
                "Tutorial source '{}' uses unsupported schema '{}'; expected '{}', '{}', or '{}'",
                display_path(&path),
                unit.schema,
                TUTORIAL_SOURCE_SCHEMA,
                LEGACY_TUTORIAL_SOURCE_SCHEMA_V3,
                LEGACY_TUTORIAL_SOURCE_SCHEMA_V2
            ));
        }
        if unit.id.trim().is_empty() || unit.title.trim().is_empty() {
            return Err(format!(
                "Tutorial source '{}' has one or more empty required fields",
                display_path(&path)
            ));
        }
        if unit.catalog.is_none() && unit.generated_chapter.is_none() {
            return Err(format!(
                "Tutorial source '{}' must define at least one of `catalog` or `generated_chapter`",
                display_path(&path)
            ));
        }
        for graphic in &unit.graphics {
            let kind = graphic.kind.trim();
            if !matches!(kind, "generated" | "screenshot") {
                return Err(format!(
                    "Tutorial source '{}' graphic '{}' has unsupported kind '{}'",
                    display_path(&path),
                    graphic.path,
                    graphic.kind
                ));
            }
            if graphic.path.trim().is_empty() || graphic.caption.trim().is_empty() {
                return Err(format!(
                    "Tutorial source '{}' contains a graphic with blank path or caption",
                    display_path(&path)
                ));
            }
            if graphic.illustrates_step == 0 {
                return Err(format!(
                    "Tutorial source '{}' graphic '{}' must reference a 1-based step",
                    display_path(&path),
                    graphic.path
                ));
            }
            if kind == "screenshot"
                && graphic
                    .capture_date
                    .as_deref()
                    .map(str::trim)
                    .unwrap_or_default()
                    .is_empty()
            {
                return Err(format!(
                    "Tutorial source '{}' screenshot graphic '{}' needs capture_date",
                    display_path(&path),
                    graphic.path
                ));
            }
        }
        let mut cartoon_ids = HashSet::new();
        for checkpoint in &unit.cartoon_checkpoints {
            if checkpoint.id.trim().is_empty()
                || checkpoint.contract.trim().is_empty()
                || checkpoint.learner_check.trim().is_empty()
                || checkpoint.nonclaims.is_empty()
                || checkpoint
                    .nonclaims
                    .iter()
                    .any(|value| value.trim().is_empty())
                || checkpoint
                    .establishes
                    .iter()
                    .any(|value| value.trim().is_empty())
            {
                return Err(format!(
                    "Tutorial source '{}' has an incomplete cartoon checkpoint",
                    display_path(&path)
                ));
            }
            if !cartoon_ids.insert(checkpoint.id.as_str()) {
                return Err(format!(
                    "Tutorial source '{}' repeats cartoon checkpoint id '{}'",
                    display_path(&path),
                    checkpoint.id
                ));
            }
        }
        if !seen_ids.insert(unit.id.clone()) {
            return Err(format!(
                "Tutorial source directory '{}' has duplicate tutorial id '{}'",
                display_path(source_dir),
                unit.id
            ));
        }
        if let Some(catalog) = &unit.catalog {
            if catalog.path.trim().is_empty()
                || catalog.entry_type.trim().is_empty()
                || catalog.status.trim().is_empty()
                || catalog.source.trim().is_empty()
            {
                return Err(format!(
                    "Tutorial source '{}' has incomplete `catalog` fields",
                    display_path(&path)
                ));
            }
            if !seen_catalog_orders.insert(catalog.order) {
                return Err(format!(
                    "Tutorial source directory '{}' has duplicate tutorial catalog order '{}'",
                    display_path(source_dir),
                    catalog.order
                ));
            }
        }
        if let Some(agent_parity) = &unit.agent_parity {
            if agent_parity.schema != TUTORIAL_AGENT_PARITY_SCHEMA {
                return Err(format!(
                    "Tutorial source '{}' uses unsupported agent parity schema '{}'; expected '{}'",
                    display_path(&path),
                    agent_parity.schema,
                    TUTORIAL_AGENT_PARITY_SCHEMA
                ));
            }
            if agent_parity.cases.is_empty() {
                return Err(format!(
                    "Tutorial source '{}' has an empty agent parity contract",
                    display_path(&path)
                ));
            }
            let mut case_ids = HashSet::new();
            for case in &agent_parity.cases {
                if case.id.trim().is_empty() || case.command.trim().is_empty() {
                    return Err(format!(
                        "Tutorial source '{}' has an agent parity case with a blank id or command",
                        display_path(&path)
                    ));
                }
                if !case_ids.insert(case.id.as_str()) {
                    return Err(format!(
                        "Tutorial source '{}' has duplicate agent parity case id '{}'",
                        display_path(&path),
                        case.id
                    ));
                }
                if case.mutating && case.execution != TutorialAgentExecutionIntent::Ask {
                    return Err(format!(
                        "Tutorial source '{}' agent parity case '{}' is mutating and must use execution='ask'",
                        display_path(&path),
                        case.id
                    ));
                }
            }
        }
        if let Some(generated) = &unit.generated_chapter {
            if generated.example_id.trim().is_empty() {
                return Err(format!(
                    "Tutorial source '{}' has incomplete `generated_chapter` fields",
                    display_path(&path)
                ));
            }
            if (unit.schema == TUTORIAL_SOURCE_SCHEMA
                || unit.schema == LEGACY_TUTORIAL_SOURCE_SCHEMA_V3)
                && generated.tier == TutorialTier::Online
                && generated
                    .local_execution_note
                    .as_deref()
                    .map(str::trim)
                    .unwrap_or_default()
                    .is_empty()
            {
                return Err(format!(
                    "Tutorial source '{}' uses v3 online chapter fields and must define `local_execution_note`",
                    display_path(&path)
                ));
            }
            if !seen_chapter_orders.insert(generated.order) {
                return Err(format!(
                    "Tutorial source directory '{}' has duplicate generated chapter order '{}'",
                    display_path(source_dir),
                    generated.order
                ));
            }
        }
        units.push(unit);
    }
    units.sort_by(|left, right| left.id.cmp(&right.id));
    Ok(units)
}

pub fn generate_tutorial_catalog_from_sources(
    meta_path: &Path,
    source_dir: &Path,
) -> Result<TutorialCatalog, String> {
    let meta = load_tutorial_catalog_meta(meta_path)?;
    let units = load_tutorial_source_units(source_dir)?;
    let group_lookup = if meta.groups.is_empty() {
        HashMap::new()
    } else {
        tutorial_group_lookup(&meta.groups)?
    };
    let (review_by_id, review_warn_after_months) =
        tutorial_review_entries_for_source_dir(source_dir)?;
    let review_today = if review_by_id.values().any(|entry| {
        entry
            .human_reviewed_at
            .as_deref()
            .is_some_and(|date| !date.trim().is_empty())
    }) {
        Some(git_review_date(meta_path, false)?)
    } else {
        None
    };
    let repo_root = tutorial_repo_root_for_source_dir(source_dir);
    let source_path_by_id = tutorial_source_path_lookup(source_dir);
    let mut entries = Vec::new();
    for unit in units {
        if let Some(entry) = unit.into_catalog_entry(
            &group_lookup,
            &review_by_id,
            review_today,
            review_warn_after_months,
            &repo_root,
            &source_path_by_id,
        )? {
            entries.push(entry);
        }
    }
    let mut ordered_entries = entries;
    ordered_entries.sort_by(|left, right| {
        left.0
            .cmp(&right.0)
            .then_with(|| left.1.id.cmp(&right.1.id))
    });
    let catalog = TutorialCatalog {
        schema: TUTORIAL_CATALOG_SCHEMA.to_string(),
        description: meta.description,
        entry_page: meta.entry_page,
        generated_runtime: meta.generated_runtime,
        entries: ordered_entries
            .into_iter()
            .map(|(_, entry)| entry)
            .collect(),
    };
    let known_ids = catalog
        .entries
        .iter()
        .map(|entry| entry.id.clone())
        .collect::<HashSet<_>>();
    validate_tutorial_catalog_navigation(&catalog.entries, &known_ids)?;
    Ok(catalog)
}

pub fn generate_tutorial_manifest_from_sources(
    meta_path: &Path,
    source_dir: &Path,
) -> Result<TutorialManifest, String> {
    let meta = load_tutorial_catalog_meta(meta_path)?;
    if meta.concepts.is_empty() {
        return Err(format!(
            "Tutorial catalog meta '{}' must define tutorial concepts for manifest generation",
            display_path(meta_path)
        ));
    }
    let units = load_tutorial_source_units(source_dir)?;
    let group_lookup = if meta.groups.is_empty() {
        HashMap::new()
    } else {
        tutorial_group_lookup(&meta.groups)?
    };
    let mut chapters = Vec::new();
    for unit in units {
        if let Some(chapter) = unit.into_manifest_chapter(&group_lookup)? {
            chapters.push(chapter);
        }
    }
    chapters.sort_by(|left, right| {
        left.order
            .cmp(&right.order)
            .then_with(|| left.id.cmp(&right.id))
    });
    let manifest = TutorialManifest {
        schema: TUTORIAL_MANIFEST_SCHEMA.to_string(),
        description: "Generated executable tutorial runtime manifest for GENtle. Used by `tutorial-generate` / `tutorial-check` and the GUI `Open Tutorial Project...` flow to map source-backed chapters onto canonical workflow examples.".to_string(),
        concepts: meta.concepts,
        chapters,
    };
    Ok(manifest)
}

pub fn write_tutorial_catalog_from_sources(
    meta_path: &Path,
    source_dir: &Path,
    output_path: &Path,
) -> Result<TutorialCatalog, String> {
    let catalog = generate_tutorial_catalog_from_sources(meta_path, source_dir)?;
    let serialized = serde_json::to_string_pretty(&catalog)
        .map_err(|e| format!("Could not serialize tutorial catalog: {e}"))?;
    fs::write(output_path, format!("{serialized}\n")).map_err(|e| {
        format!(
            "Could not write tutorial catalog '{}': {e}",
            display_path(output_path)
        )
    })?;
    Ok(catalog)
}

pub fn write_tutorial_manifest_from_sources(
    meta_path: &Path,
    source_dir: &Path,
    output_path: &Path,
) -> Result<TutorialManifest, String> {
    let manifest = generate_tutorial_manifest_from_sources(meta_path, source_dir)?;
    let serialized = serde_json::to_string_pretty(&manifest)
        .map_err(|e| format!("Could not serialize tutorial manifest: {e}"))?;
    fs::write(output_path, format!("{serialized}\n")).map_err(|e| {
        format!(
            "Could not write tutorial manifest '{}': {e}",
            display_path(output_path)
        )
    })?;
    Ok(manifest)
}

pub fn check_tutorial_catalog_generated(
    meta_path: &Path,
    source_dir: &Path,
    output_path: &Path,
) -> Result<TutorialCatalog, String> {
    if !output_path.exists() {
        return Err(format!(
            "Expected tutorial catalog '{}' does not exist. Run `tutorial-catalog-generate` first.",
            display_path(output_path)
        ));
    }
    let expected = generate_tutorial_catalog_from_sources(meta_path, source_dir)?;
    let expected_bytes = format!(
        "{}\n",
        serde_json::to_string_pretty(&expected)
            .map_err(|e| format!("Could not serialize expected tutorial catalog: {e}"))?
    )
    .into_bytes();
    let actual_bytes = fs::read(output_path).map_err(|e| {
        format!(
            "Could not read tutorial catalog '{}': {e}",
            display_path(output_path)
        )
    })?;
    if actual_bytes != expected_bytes {
        return Err(format!(
            "Committed tutorial catalog '{}' does not match generated output. Run `tutorial-catalog-generate`.",
            display_path(output_path)
        ));
    }
    Ok(expected)
}

pub fn check_tutorial_manifest_generated(
    meta_path: &Path,
    source_dir: &Path,
    output_path: &Path,
) -> Result<TutorialManifest, String> {
    if !output_path.exists() {
        return Err(format!(
            "Expected tutorial manifest '{}' does not exist. Run `tutorial-manifest-generate` first.",
            display_path(output_path)
        ));
    }
    let expected = generate_tutorial_manifest_from_sources(meta_path, source_dir)?;
    let expected_bytes = format!(
        "{}\n",
        serde_json::to_string_pretty(&expected)
            .map_err(|e| format!("Could not serialize expected tutorial manifest: {e}"))?
    )
    .into_bytes();
    let actual_bytes = fs::read(output_path).map_err(|e| {
        format!(
            "Could not read tutorial manifest '{}': {e}",
            display_path(output_path)
        )
    })?;
    if actual_bytes != expected_bytes {
        return Err(format!(
            "Committed tutorial manifest '{}' does not match generated output. Run `tutorial-manifest-generate`.",
            display_path(output_path)
        ));
    }
    Ok(expected)
}

pub fn load_tutorial_manifest(manifest_path: &Path) -> Result<TutorialManifest, String> {
    let manifest = parse_tutorial_manifest(manifest_path)?;
    if !is_supported_tutorial_manifest_schema(&manifest.schema) {
        return Err(format!(
            "Tutorial manifest '{}' uses unsupported schema '{}'; expected '{}' or '{}'",
            display_path(manifest_path),
            manifest.schema,
            TUTORIAL_MANIFEST_SCHEMA,
            LEGACY_TUTORIAL_MANIFEST_SCHEMA_V1
        ));
    }
    if manifest.description.trim().is_empty() {
        return Err(format!(
            "Tutorial manifest '{}' has empty description",
            display_path(manifest_path)
        ));
    }
    if manifest.chapters.is_empty() {
        return Err(format!(
            "Tutorial manifest '{}' has no chapters",
            display_path(manifest_path)
        ));
    }
    if manifest.concepts.is_empty() {
        return Err(format!(
            "Tutorial manifest '{}' has no concept definitions",
            display_path(manifest_path)
        ));
    }
    let concept_by_id = tutorial_concept_lookup(&manifest.concepts).map_err(|e| {
        format!(
            "Tutorial manifest '{}' concept validation error: {e}",
            display_path(manifest_path)
        )
    })?;
    let chapter_ids = manifest
        .chapters
        .iter()
        .map(|chapter| chapter.id.clone())
        .collect::<HashSet<_>>();
    let mut seen_ids: HashSet<String> = HashSet::new();
    let mut seen_orders: HashSet<usize> = HashSet::new();
    for chapter in &manifest.chapters {
        if chapter.id.trim().is_empty() {
            return Err(format!(
                "Tutorial manifest '{}' contains chapter with empty id",
                display_path(manifest_path)
            ));
        }
        if chapter.title.trim().is_empty() {
            return Err(format!("Tutorial chapter '{}' has empty title", chapter.id));
        }
        if chapter.example_id.trim().is_empty() {
            return Err(format!(
                "Tutorial chapter '{}' has empty example_id",
                chapter.id
            ));
        }
        if chapter.learning_objectives.is_empty() {
            return Err(format!(
                "Tutorial chapter '{}' must define at least one learning objective",
                chapter.id
            ));
        }
        if chapter.use_cases.is_empty() {
            return Err(format!(
                "Tutorial chapter '{}' must define at least one use-case context",
                chapter.id
            ));
        }
        if chapter.tier != TutorialTier::Online && chapter.gui_steps.is_empty() {
            return Err(format!(
                "Tutorial chapter '{}' must define at least one GUI-first step",
                chapter.id
            ));
        }
        if chapter.concepts.is_empty() {
            return Err(format!(
                "Tutorial chapter '{}' must reference at least one concept",
                chapter.id
            ));
        }
        if let Some(guide_path) = &chapter.guide_path
            && guide_path.trim().is_empty()
        {
            return Err(format!(
                "Tutorial chapter '{}' contains blank guide_path",
                chapter.id
            ));
        }
        if !seen_ids.insert(chapter.id.clone()) {
            return Err(format!(
                "Tutorial manifest '{}' has duplicate chapter id '{}'",
                display_path(manifest_path),
                chapter.id
            ));
        }
        if !seen_orders.insert(chapter.order) {
            return Err(format!(
                "Tutorial manifest '{}' has duplicate chapter order '{}'",
                display_path(manifest_path),
                chapter.order
            ));
        }
        for retain in &chapter.retain_outputs {
            if retain.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains blank retain_outputs entry",
                    chapter.id
                ));
            }
        }
        for graphic in &chapter.graphics {
            let kind = graphic.kind.trim();
            if !matches!(kind, "generated" | "screenshot") {
                return Err(format!(
                    "Tutorial chapter '{}' graphic '{}' has unsupported kind '{}'",
                    chapter.id, graphic.path, graphic.kind
                ));
            }
            if graphic.path.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains graphic with blank path",
                    chapter.id
                ));
            }
            if graphic.caption.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' graphic '{}' needs a caption",
                    chapter.id, graphic.path
                ));
            }
            if graphic.illustrates_step == 0 || graphic.illustrates_step > chapter.gui_steps.len() {
                return Err(format!(
                    "Tutorial chapter '{}' graphic '{}' references step {}, but the chapter has {} GUI steps",
                    chapter.id,
                    graphic.path,
                    graphic.illustrates_step,
                    chapter.gui_steps.len()
                ));
            }
            if kind == "screenshot"
                && graphic
                    .capture_date
                    .as_deref()
                    .map(str::trim)
                    .unwrap_or_default()
                    .is_empty()
            {
                return Err(format!(
                    "Tutorial chapter '{}' screenshot graphic '{}' needs capture_date",
                    chapter.id, graphic.path
                ));
            }
        }
        let mut cartoon_ids = HashSet::new();
        for checkpoint in &chapter.cartoon_checkpoints {
            if checkpoint.id.trim().is_empty()
                || checkpoint.contract.trim().is_empty()
                || checkpoint.learner_check.trim().is_empty()
                || checkpoint.nonclaims.is_empty()
                || checkpoint
                    .nonclaims
                    .iter()
                    .any(|value| value.trim().is_empty())
                || checkpoint
                    .establishes
                    .iter()
                    .any(|value| value.trim().is_empty())
            {
                return Err(format!(
                    "Tutorial chapter '{}' has an incomplete cartoon checkpoint",
                    chapter.id
                ));
            }
            if !cartoon_ids.insert(checkpoint.id.as_str()) {
                return Err(format!(
                    "Tutorial chapter '{}' repeats cartoon checkpoint id '{}'",
                    chapter.id, checkpoint.id
                ));
            }
        }
        for checkpoint in &chapter.checkpoints {
            if checkpoint.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains blank checkpoints entry",
                    chapter.id
                ));
            }
        }
        for objective in &chapter.learning_objectives {
            if objective.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains blank learning objective",
                    chapter.id
                ));
            }
        }
        for use_case in &chapter.use_cases {
            if use_case.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains blank use_case entry",
                    chapter.id
                ));
            }
        }
        for gui_step in &chapter.gui_steps {
            if gui_step.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains blank gui_steps entry",
                    chapter.id
                ));
            }
        }
        for (field, values) in [
            ("step_titles", &chapter.step_titles),
            ("agent_steps", &chapter.agent_steps),
            ("step_rationales", &chapter.step_rationales),
        ] {
            if values.len() > chapter.gui_steps.len() {
                return Err(format!(
                    "Tutorial chapter '{}' has more {field} than gui_steps",
                    chapter.id
                ));
            }
            if values.iter().any(|value| value.trim().is_empty()) {
                return Err(format!(
                    "Tutorial chapter '{}' contains blank {field} entry",
                    chapter.id
                ));
            }
        }
        if chapter.cli_steps.len() > chapter.gui_steps.len() {
            return Err(format!(
                "Tutorial chapter '{}' has more cli_steps than gui_steps",
                chapter.id
            ));
        }
        for cli_step in &chapter.cli_steps {
            if cli_step.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains blank cli_steps entry",
                    chapter.id
                ));
            }
        }
        if chapter.step_expectations.len() > chapter.gui_steps.len() {
            return Err(format!(
                "Tutorial chapter '{}' has more step_expectations than gui_steps",
                chapter.id
            ));
        }
        for expectation in &chapter.step_expectations {
            if expectation.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains blank step_expectations entry",
                    chapter.id
                ));
            }
        }
        if let Some(local_execution_note) = &chapter.local_execution_note
            && local_execution_note.trim().is_empty()
        {
            return Err(format!(
                "Tutorial chapter '{}' contains blank local_execution_note",
                chapter.id
            ));
        }
        for prerequisite in &chapter.prerequisites {
            if prerequisite.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains blank prerequisites entry",
                    chapter.id
                ));
            }
            if prerequisite == &chapter.id {
                return Err(format!(
                    "Tutorial chapter '{}' cannot list itself as a prerequisite",
                    chapter.id
                ));
            }
            if !chapter_ids.contains(prerequisite) {
                return Err(format!(
                    "Tutorial chapter '{}' references unknown prerequisite '{}'",
                    chapter.id, prerequisite
                ));
            }
        }
        for concept_id in &chapter.concepts {
            if concept_id.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains blank concept id",
                    chapter.id
                ));
            }
            if !concept_by_id.contains_key(concept_id) {
                return Err(format!(
                    "Tutorial chapter '{}' references unknown concept id '{}'",
                    chapter.id, concept_id
                ));
            }
        }
        for note in &chapter.parameter_notes {
            if note.parameter.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains parameter note with empty parameter",
                    chapter.id
                ));
            }
            if note.where_used.trim().is_empty()
                && note.why_it_matters.trim().is_empty()
                && note.how_to_derive.trim().is_empty()
                && note.omit_when.trim().is_empty()
            {
                return Err(format!(
                    "Tutorial chapter '{}' parameter note '{}' needs explanatory text",
                    chapter.id, note.parameter
                ));
            }
        }
        for command in &chapter.follow_up_commands {
            if command.trim().is_empty() {
                return Err(format!(
                    "Tutorial chapter '{}' contains blank follow_up_commands entry",
                    chapter.id
                ));
            }
        }
    }
    Ok(manifest)
}

pub fn load_tutorial_review_manifest(
    manifest_path: &Path,
) -> Result<TutorialReviewManifest, String> {
    let manifest = parse_tutorial_review_manifest(manifest_path)?;
    if manifest.schema != TUTORIAL_REVIEW_MANIFEST_SCHEMA {
        return Err(format!(
            "Tutorial review manifest '{}' uses unsupported schema '{}'; expected '{}'",
            display_path(manifest_path),
            manifest.schema,
            TUTORIAL_REVIEW_MANIFEST_SCHEMA
        ));
    }
    if manifest.warn_after_months == 0 {
        return Err(format!(
            "Tutorial review manifest '{}' must set warn_after_months greater than 0",
            display_path(manifest_path)
        ));
    }
    let mut seen_ids: HashSet<String> = HashSet::new();
    for entry in &manifest.entries {
        if entry.tutorial_id.trim().is_empty()
            || entry.tutorial_kind.trim().is_empty()
            || entry.tutorial_status.trim().is_empty()
        {
            return Err(format!(
                "Tutorial review manifest '{}' contains an entry with empty required fields",
                display_path(manifest_path)
            ));
        }
        if !matches!(
            entry.tutorial_kind.as_str(),
            "guided_walkthrough" | "generated_chapter"
        ) {
            return Err(format!(
                "Tutorial review manifest '{}' entry '{}' has unsupported tutorial_kind '{}'",
                display_path(manifest_path),
                entry.tutorial_id,
                entry.tutorial_kind
            ));
        }
        if !matches!(entry.tutorial_status.as_str(), "active" | "deprecated") {
            return Err(format!(
                "Tutorial review manifest '{}' entry '{}' has unsupported tutorial_status '{}'",
                display_path(manifest_path),
                entry.tutorial_id,
                entry.tutorial_status
            ));
        }
        if !seen_ids.insert(entry.tutorial_id.clone()) {
            return Err(format!(
                "Tutorial review manifest '{}' has duplicate tutorial id '{}'",
                display_path(manifest_path),
                entry.tutorial_id
            ));
        }
        validate_optional_review_date(
            manifest_path,
            &entry.tutorial_id,
            "codex_reviewed_at",
            entry.codex_reviewed_at.as_deref(),
        )?;
        validate_optional_review_date(
            manifest_path,
            &entry.tutorial_id,
            "human_reviewed_at",
            entry.human_reviewed_at.as_deref(),
        )?;
    }
    Ok(manifest)
}

fn validate_optional_review_date(
    manifest_path: &Path,
    tutorial_id: &str,
    field: &str,
    value: Option<&str>,
) -> Result<(), String> {
    if let Some(value) = value {
        parse_review_date(value).map_err(|e| {
            format!(
                "Tutorial review manifest '{}' entry '{}' has invalid {} '{}': {e}",
                display_path(manifest_path),
                tutorial_id,
                field,
                value
            )
        })?;
    }
    Ok(())
}

fn example_lookup(examples: &[LoadedWorkflowExample]) -> HashMap<String, LoadedWorkflowExample> {
    let mut by_id = HashMap::new();
    for loaded in examples {
        by_id.insert(loaded.example.id.clone(), loaded.clone());
    }
    by_id
}

fn tutorial_concept_lookup(
    concepts: &[TutorialConcept],
) -> Result<HashMap<String, TutorialConcept>, String> {
    let mut by_id = HashMap::new();
    for concept in concepts {
        if concept.id.trim().is_empty() {
            return Err("Tutorial concept id must not be empty".to_string());
        }
        if concept.name.trim().is_empty() {
            return Err(format!("Tutorial concept '{}' has empty name", concept.id));
        }
        if by_id.insert(concept.id.clone(), concept.clone()).is_some() {
            return Err(format!("Duplicate tutorial concept id '{}'", concept.id));
        }
    }
    Ok(by_id)
}

fn concept_occurrences(sorted_chapters: &[TutorialChapter]) -> HashMap<String, Vec<usize>> {
    let mut occurrences: HashMap<String, Vec<usize>> = HashMap::new();
    for (chapter_index, chapter) in sorted_chapters.iter().enumerate() {
        for concept_id in &chapter.concepts {
            occurrences
                .entry(concept_id.clone())
                .or_default()
                .push(chapter_index);
        }
    }
    occurrences
}

fn parse_review_date(raw: &str) -> Result<(i32, u32, u32), String> {
    let mut parts = raw.split('-');
    let year = parts
        .next()
        .ok_or_else(|| "missing year".to_string())?
        .parse::<i32>()
        .map_err(|e| format!("invalid year: {e}"))?;
    let month = parts
        .next()
        .ok_or_else(|| "missing month".to_string())?
        .parse::<u32>()
        .map_err(|e| format!("invalid month: {e}"))?;
    let day = parts
        .next()
        .ok_or_else(|| "missing day".to_string())?
        .parse::<u32>()
        .map_err(|e| format!("invalid day: {e}"))?;
    if parts.next().is_some() {
        return Err("expected YYYY-MM-DD".to_string());
    }
    if !(1..=12).contains(&month) {
        return Err("month must be in 1..=12".to_string());
    }
    let max_day = match month {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 if is_leap_year(year) => 29,
        2 => 28,
        _ => unreachable!(),
    };
    if day == 0 || day > max_day {
        return Err(format!("day must be in 1..={max_day}"));
    }
    Ok((year, month, day))
}

fn is_leap_year(year: i32) -> bool {
    (year % 4 == 0 && year % 100 != 0) || year % 400 == 0
}

fn review_date_is_stale(reviewed_at: &str, today: (i32, u32, u32), warn_after_months: u32) -> bool {
    let Ok((review_year, review_month, review_day)) = parse_review_date(reviewed_at) else {
        return false;
    };
    let review_total_months = review_year as i64 * 12 + review_month as i64;
    let today_total_months = today.0 as i64 * 12 + today.1 as i64;
    let month_delta = today_total_months - review_total_months;
    month_delta > warn_after_months as i64
        || (month_delta == warn_after_months as i64 && today.2 >= review_day)
}

fn review_date_after(left: (i32, u32, u32), right: (i32, u32, u32)) -> bool {
    left > right
}

fn git_repo_root_for_path(path: &Path) -> Option<PathBuf> {
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        env::current_dir().ok()?.join(path)
    };
    let mut current = absolute.parent()?;
    loop {
        if current.join(".git").exists() {
            return Some(current.to_path_buf());
        }
        current = current.parent()?;
    }
}

fn git_review_date(path: &Path, path_history: bool) -> Result<(i32, u32, u32), String> {
    let unavailable = || {
        format!(
            "Tutorial review history unavailable for '{}'; restore full Git history before generating or checking reviewed tutorials (checkout mtimes are not evidence)",
            tutorial_review_dependency_path(path)
        )
    };
    let repo_root = git_repo_root_for_path(path).ok_or_else(unavailable)?;
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        env::current_dir().map_err(|_| unavailable())?.join(path)
    };
    let relative = absolute
        .strip_prefix(&repo_root)
        .map_err(|_| unavailable())?;
    let mut command = Command::new("git");
    command
        .arg("--literal-pathspecs")
        .arg("-C")
        .arg(&repo_root)
        .arg("log")
        .arg("-1")
        .arg("--format=%ct");
    if path_history {
        command.arg("--").arg(relative);
    }
    let output = command.output().map_err(|_| unavailable())?;
    if !output.status.success() {
        return Err(unavailable());
    }
    let stdout = String::from_utf8(output.stdout).map_err(|_| unavailable())?;
    let seconds = stdout.trim().parse::<i64>().map_err(|_| unavailable())?;
    Ok(civil_from_unix_days(seconds.div_euclid(86_400)))
}

fn tutorial_review_dependency_path(path: &Path) -> String {
    let absolute = if path.is_absolute() {
        Some(path.to_path_buf())
    } else {
        env::current_dir().ok().map(|cwd| cwd.join(path))
    };
    absolute
        .as_deref()
        .and_then(|absolute| {
            let root = git_repo_root_for_path(absolute)?;
            Some(display_path(absolute.strip_prefix(root).ok()?))
        })
        .unwrap_or_else(|| display_path(path))
}

fn tutorial_repo_root_for_source_dir(source_dir: &Path) -> PathBuf {
    source_dir
        .parent()
        .and_then(Path::parent)
        .and_then(Path::parent)
        .map(Path::to_path_buf)
        .unwrap_or_else(|| PathBuf::from("."))
}

fn tutorial_issue_template_name(path: &str) -> &'static str {
    match path {
        TUTORIAL_ARTIFACT_ISSUE_TEMPLATE_PATH => "Tutorial artifact/figure problem",
        TUTORIAL_EXECUTION_ISSUE_TEMPLATE_PATH => "Tutorial execution failure",
        _ => "Tutorial confusion",
    }
}

fn current_utc_review_date() -> Option<(i32, u32, u32)> {
    let seconds = SystemTime::now().duration_since(UNIX_EPOCH).ok()?.as_secs();
    Some(civil_from_unix_days((seconds / 86_400) as i64))
}

fn civil_from_unix_days(days_since_epoch: i64) -> (i32, u32, u32) {
    let z = days_since_epoch + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let year = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = mp + if mp < 10 { 3 } else { -9 };
    let year = year + if month <= 2 { 1 } else { 0 };
    (year as i32, month as u32, day as u32)
}

fn chapter_link_label(chapter: &TutorialChapter) -> String {
    format!("Chapter {}: {}", chapter.order, chapter.title)
}

fn chapter_link_target(chapter: &TutorialChapter, from_readme: bool) -> String {
    let filename = markdown_path_for_chapter(chapter);
    if from_readme {
        format!("./chapters/{filename}")
    } else {
        format!("./{filename}")
    }
}

pub fn validate_tutorial_manifest_against_examples(
    manifest: &TutorialManifest,
    examples: &[LoadedWorkflowExample],
) -> Result<(), String> {
    let by_id = example_lookup(examples);
    let concept_by_id = tutorial_concept_lookup(&manifest.concepts)?;
    let mut concept_used: HashSet<String> = HashSet::new();
    for chapter in &manifest.chapters {
        let loaded = by_id.get(&chapter.example_id).ok_or_else(|| {
            format!(
                "Tutorial chapter '{}' references unknown example id '{}'",
                chapter.id, chapter.example_id
            )
        })?;
        if chapter.tier == TutorialTier::Core && loaded.example.test_mode != ExampleTestMode::Always
        {
            return Err(format!(
                "Tutorial chapter '{}' is tier 'core' but example '{}' is test_mode '{}'",
                chapter.id,
                chapter.example_id,
                loaded.example.test_mode.as_str()
            ));
        }
        if chapter.tier == TutorialTier::Online
            && loaded.example.test_mode != ExampleTestMode::Online
        {
            return Err(format!(
                "Tutorial chapter '{}' is tier 'online' but example '{}' is test_mode '{}'",
                chapter.id,
                chapter.example_id,
                loaded.example.test_mode.as_str()
            ));
        }
        if loaded.example.test_mode == ExampleTestMode::OptionalBlast
            && !chapter.retain_outputs.is_empty()
        {
            return Err(format!(
                "Tutorial chapter '{}' uses optional_blast and cannot retain runtime outputs during documentation generation",
                chapter.id
            ));
        }
        if let Some(acceptance) = &chapter.gui_acceptance {
            validate_tutorial_gui_acceptance(chapter, acceptance, &by_id)?;
        }
        for concept_id in &chapter.concepts {
            if !concept_by_id.contains_key(concept_id) {
                return Err(format!(
                    "Tutorial chapter '{}' references unknown concept id '{}'",
                    chapter.id, concept_id
                ));
            }
            concept_used.insert(concept_id.clone());
        }
    }
    for concept_id in concept_by_id.keys() {
        if !concept_used.contains(concept_id) {
            return Err(format!(
                "Tutorial concept '{}' is defined but not used in any chapter",
                concept_id
            ));
        }
    }
    Ok(())
}

fn validate_tutorial_gui_acceptance(
    chapter: &TutorialChapter,
    acceptance: &TutorialGuiAcceptance,
    examples: &HashMap<String, LoadedWorkflowExample>,
) -> Result<(), String> {
    let context = format!("Tutorial chapter '{}' GUI acceptance", chapter.id);
    if acceptance.schema != TUTORIAL_GUI_ACCEPTANCE_SCHEMA {
        return Err(format!(
            "{context} uses schema '{}' (expected '{}')",
            acceptance.schema, TUTORIAL_GUI_ACCEPTANCE_SCHEMA
        ));
    }
    for (role, project) in [
        ("starter", &acceptance.starter),
        ("oracle", &acceptance.oracle),
    ] {
        if project.example_id.trim().is_empty() {
            return Err(format!("{context} {role}.example_id must not be empty"));
        }
        if !examples.contains_key(project.example_id.as_str()) {
            return Err(format!(
                "{context} {role} references unknown example id '{}'",
                project.example_id
            ));
        }
        for (source_seq_id, target_seq_id) in &project.seq_id_map {
            if source_seq_id.trim().is_empty() || target_seq_id.trim().is_empty() {
                return Err(format!(
                    "{context} {role}.seq_id_map requires non-empty source and target sequence ids"
                ));
            }
        }
    }
    validate_tutorial_fact_expression(
        &format!("{context} completion_condition"),
        &acceptance.completion_condition,
    )?;
    if acceptance.steps.is_empty() {
        return Err(format!("{context} must declare at least one step"));
    }
    let mut step_ids = HashSet::new();
    for step in &acceptance.steps {
        if step.id.trim().is_empty() || !step_ids.insert(step.id.as_str()) {
            return Err(format!(
                "{context} contains an empty or duplicate step id '{}'",
                step.id
            ));
        }
        if step.prose_step == 0 || step.prose_step > chapter.gui_steps.len() {
            return Err(format!(
                "{context} step '{}' prose_step {} is outside gui_steps 1..={}",
                step.id,
                step.prose_step,
                chapter.gui_steps.len()
            ));
        }
        if step.window.trim().is_empty() || step.target.trim().is_empty() {
            return Err(format!(
                "{context} step '{}' requires non-empty window and target ids",
                step.id
            ));
        }
        let window_spec = tutorial_gui_control(step.window.as_str()).ok_or_else(|| {
            format!(
                "{context} step '{}' references uncatalogued window '{}'",
                step.id, step.window
            )
        })?;
        if window_spec.semantic_id != window_spec.window_id
            || !window_spec.allowed_interactions.is_empty()
        {
            return Err(format!(
                "{context} step '{}' window '{}' is not a catalogued window identity",
                step.id, step.window
            ));
        }
        let target_spec = tutorial_gui_control(step.target.as_str()).ok_or_else(|| {
            format!(
                "{context} step '{}' references tutorial-ineligible target '{}'",
                step.id, step.target
            )
        })?;
        if target_spec.window_id != step.window {
            return Err(format!(
                "{context} step '{}' target '{}' belongs to window '{}', not '{}'",
                step.id, step.target, target_spec.window_id, step.window
            ));
        }
        let feature_target = matches!(
            step.target.as_str(),
            "dna.feature_tree.row" | "dna.feature_tree.group"
        );
        if feature_target || step.subject.contains_key("feature_index") {
            let index = step.subject.get("feature_index").and_then(|value| {
                value
                    .parse::<usize>()
                    .ok()
                    .filter(|index| index.to_string() == *value)
            });
            if !feature_target
                || index.is_none()
                || step
                    .subject
                    .get("sequence")
                    .is_none_or(|value| value.trim().is_empty())
            {
                return Err(format!(
                    "{context} step '{}' requires an exact sequence/feature_index binding for a feature-tree target",
                    step.id
                ));
            }
        }
        let interaction_kind = tutorial_gui_interaction_kind(&step.interaction);
        if !target_spec.allowed_interactions.contains(&interaction_kind) {
            return Err(format!(
                "{context} step '{}' interaction {:?} is not allowed for target '{}'",
                step.id, interaction_kind, step.target
            ));
        }
        if step.persists_project_state != target_spec.authority.persists_project_state() {
            return Err(format!(
                "{context} step '{}' persists_project_state={} disagrees with target '{}' authority ({})",
                step.id,
                step.persists_project_state,
                step.target,
                target_spec.authority.persists_project_state()
            ));
        }
        if step.scientific_effect != target_spec.authority.requires_scientific_effect() {
            return Err(format!(
                "{context} step '{}' scientific_effect={} disagrees with target '{}' authority ({})",
                step.id,
                step.scientific_effect,
                step.target,
                target_spec.authority.requires_scientific_effect()
            ));
        }
        if acceptance.view_only && (step.persists_project_state || step.scientific_effect) {
            return Err(format!(
                "{context} view-only step '{}' must not persist project or scientific state",
                step.id
            ));
        }
        match (
            step.scientific_effect,
            step.before.is_some(),
            step.after.is_some(),
        ) {
            (true, true, true) => {}
            (true, _, _) => {
                return Err(format!(
                    "{context} scientific-effect step '{}' requires before and after fact expressions",
                    step.id
                ));
            }
            (false, false, false) => {}
            (false, _, _) => {
                return Err(format!(
                    "{context} step '{}' without a scientific effect must not declare before or after facts",
                    step.id
                ));
            }
        }
        if step.allow_preexisting && !step.scientific_effect {
            return Err(format!(
                "{context} step '{}' without a scientific effect cannot allow a pre-existing effect",
                step.id
            ));
        }
        match &step.interaction {
            TutorialGuiInteraction::ReplaceText { text } => {
                let policy = target_spec.text_policy.ok_or_else(|| {
                    format!(
                        "{context} step '{}' target '{}' has no replacement-text policy",
                        step.id, step.target
                    )
                })?;
                validate_replacement_text(policy, text).map_err(|error| {
                    format!(
                        "{context} step '{}' replacement text is invalid for '{}': {error}",
                        step.id, step.target
                    )
                })?;
            }
            TutorialGuiInteraction::PressKey { key } if key.trim().is_empty() => {
                return Err(format!(
                    "{context} step '{}' press_key value must not be empty",
                    step.id
                ));
            }
            TutorialGuiInteraction::Scroll { clicks, .. } if !(1..=20).contains(clicks) => {
                return Err(format!(
                    "{context} step '{}' scroll clicks must be in 1..=20",
                    step.id
                ));
            }
            _ => {}
        }
        if step.scientific_effect
            && !step.verifiers.iter().any(|verifier| {
                !matches!(
                    verifier,
                    TutorialGuiVerifier::VisibleClaim { .. }
                        | TutorialGuiVerifier::DnaWindows { .. }
                )
            })
        {
            return Err(format!(
                "{context} scientific-effect step '{}' requires at least one engine/report/artifact/state verifier",
                step.id
            ));
        }
        if let Some(before) = &step.before {
            validate_tutorial_fact_expression(
                &format!("{context} step '{}' before", step.id),
                before,
            )?;
        }
        if let Some(after) = &step.after {
            validate_tutorial_fact_expression(
                &format!("{context} step '{}' after", step.id),
                after,
            )?;
        }
        for verifier in &step.verifiers {
            validate_tutorial_gui_verifier(&context, step, verifier)?;
        }
    }
    Ok(())
}

fn tutorial_gui_interaction_kind(
    interaction: &TutorialGuiInteraction,
) -> TutorialGuiInteractionKind {
    match interaction {
        TutorialGuiInteraction::Click => TutorialGuiInteractionKind::Click,
        TutorialGuiInteraction::RightClick => TutorialGuiInteractionKind::RightClick,
        TutorialGuiInteraction::DoubleClick => TutorialGuiInteractionKind::DoubleClick,
        TutorialGuiInteraction::ReplaceText { .. } => TutorialGuiInteractionKind::ReplaceText,
        TutorialGuiInteraction::SetCheckbox { .. } => TutorialGuiInteractionKind::SetCheckbox,
        TutorialGuiInteraction::SelectTab => TutorialGuiInteractionKind::SelectTab,
        TutorialGuiInteraction::PressKey { .. } => TutorialGuiInteractionKind::PressKey,
        TutorialGuiInteraction::Scroll { .. } => TutorialGuiInteractionKind::Scroll,
    }
}

fn validate_tutorial_fact_expression(
    context: &str,
    expression: &FactExpression,
) -> Result<(), String> {
    match expression {
        FactExpression::All { all } => {
            if all.is_empty() {
                return Err(format!(
                    "{context} must not contain an empty all expression"
                ));
            }
            for child in all {
                validate_tutorial_fact_expression(context, child)?;
            }
        }
        FactExpression::Any { any } => {
            if any.is_empty() {
                return Err(format!(
                    "{context} must not contain an empty any expression"
                ));
            }
            for child in any {
                validate_tutorial_fact_expression(context, child)?;
            }
        }
        FactExpression::Not { not } => validate_tutorial_fact_expression(context, not)?,
        FactExpression::Atom(atom) => {
            if atom.fact.trim().is_empty() {
                return Err(format!(
                    "{context} contains an atom with an empty fact name"
                ));
            }
        }
    }
    Ok(())
}

fn valid_tutorial_json_path(path: &str) -> bool {
    !path.is_empty()
        && path.split('.').all(|segment| {
            !segment.is_empty()
                && segment
                    .bytes()
                    .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'-'))
        })
}

fn valid_numeric_comparison_op(op: &str) -> bool {
    matches!(
        op,
        "eq" | "=" | "==" | "ne" | "!=" | "gt" | ">" | "gte" | ">=" | "lt" | "<" | "lte" | "<="
    )
}

fn validate_tutorial_gui_report_assertion(
    context: &str,
    assertion: &TutorialGuiReportAssertion,
) -> Result<(), String> {
    match assertion {
        TutorialGuiReportAssertion::Value {
            path,
            equals,
            compare,
            non_empty,
        } => {
            if !valid_tutorial_json_path(path) {
                return Err(format!("{context} has invalid report field path '{path}'"));
            }
            if equals.is_none() && compare.is_none() && !non_empty {
                return Err(format!(
                    "{context} report value assertion '{path}' must declare equals, compare, or non_empty"
                ));
            }
            if let Some(compare) = compare {
                if !valid_numeric_comparison_op(compare.op.as_str())
                    || compare.value.as_f64().is_none()
                {
                    return Err(format!(
                        "{context} report value assertion '{path}' requires a supported numeric comparison"
                    ));
                }
            }
        }
        TutorialGuiReportAssertion::Relation {
            left_path,
            op,
            right_path,
        } => {
            if !valid_tutorial_json_path(left_path) || !valid_tutorial_json_path(right_path) {
                return Err(format!(
                    "{context} report relation requires valid left_path and right_path"
                ));
            }
            if !valid_numeric_comparison_op(op) {
                return Err(format!(
                    "{context} report relation uses unsupported comparison '{op}'"
                ));
            }
        }
    }
    Ok(())
}

fn validate_tutorial_gui_verifier(
    context: &str,
    step: &TutorialGuiAcceptanceStep,
    verifier: &TutorialGuiVerifier,
) -> Result<(), String> {
    let verifier_context = format!("{context} step '{}' verifier", step.id);
    match verifier {
        TutorialGuiVerifier::Facts { expression } => {
            validate_tutorial_fact_expression(&verifier_context, expression)?;
        }
        TutorialGuiVerifier::ExpectedEffects {
            capability_id,
            args,
        } => {
            if capability_id.trim().is_empty() {
                return Err(format!(
                    "{verifier_context} capability_id must not be empty"
                ));
            }
            if args
                .iter()
                .any(|(key, value)| key.trim().is_empty() || value.trim().is_empty())
            {
                return Err(format!(
                    "{verifier_context} expected-effect args must not contain empty keys or values"
                ));
            }
        }
        TutorialGuiVerifier::Report {
            report_id,
            schema,
            required_fields,
            assertions,
        } => {
            if report_id.trim().is_empty() || schema.trim().is_empty() {
                return Err(format!(
                    "{verifier_context} report_id and schema must not be empty"
                ));
            }
            if required_fields.is_empty() && assertions.is_empty() {
                return Err(format!(
                    "{verifier_context} report must declare required_fields or assertions"
                ));
            }
            for field in required_fields {
                if !valid_tutorial_json_path(field) {
                    return Err(format!(
                        "{verifier_context} has invalid required report field '{field}'"
                    ));
                }
            }
            for assertion in assertions {
                validate_tutorial_gui_report_assertion(&verifier_context, assertion)?;
            }
        }
        TutorialGuiVerifier::Artifact {
            path,
            sha256,
            schema,
            required_attributes,
        } => {
            let artifact_path = Path::new(path);
            if path.trim().is_empty()
                || artifact_path.is_absolute()
                || artifact_path.components().any(|component| {
                    matches!(
                        component,
                        std::path::Component::ParentDir
                            | std::path::Component::RootDir
                            | std::path::Component::Prefix(_)
                    )
                })
            {
                return Err(format!(
                    "{verifier_context} artifact path must stay relative to the isolated run directory"
                ));
            }
            if let Some(sha256) = sha256
                && (sha256.len() != 64 || !sha256.bytes().all(|byte| byte.is_ascii_hexdigit()))
            {
                return Err(format!(
                    "{verifier_context} artifact sha256 must be exactly 64 hexadecimal characters"
                ));
            }
            let structured = schema
                .as_ref()
                .is_some_and(|value| !value.trim().is_empty())
                && !required_attributes.is_empty()
                && required_attributes
                    .iter()
                    .all(|value| !value.trim().is_empty());
            if sha256.is_none() && !structured {
                return Err(format!(
                    "{verifier_context} artifact requires sha256 or a schema with required_attributes"
                ));
            }
        }
        TutorialGuiVerifier::DnaWindows { seq_ids } => {
            if seq_ids.is_empty()
                || seq_ids.iter().any(|id| id.trim().is_empty())
                || seq_ids.iter().collect::<HashSet<_>>().len() != seq_ids.len()
            {
                return Err(format!(
                    "{verifier_context} DNA windows require non-empty, distinct seq_ids"
                ));
            }
        }
        TutorialGuiVerifier::State { seq_ids, .. } => {
            if seq_ids.is_empty() || seq_ids.iter().any(|seq_id| seq_id.trim().is_empty()) {
                return Err(format!(
                    "{verifier_context} state verifier requires non-empty seq_ids"
                ));
            }
        }
        TutorialGuiVerifier::VisibleClaim {
            semantic_id,
            visible,
            enabled,
            selected,
            outcome_role,
        } => {
            if tutorial_gui_control(semantic_id).is_none() {
                return Err(format!(
                    "{verifier_context} references uncatalogued semantic id '{semantic_id}'"
                ));
            }
            if visible.is_none()
                && enabled.is_none()
                && selected.is_none()
                && outcome_role.is_none()
            {
                return Err(format!(
                    "{verifier_context} visible_claim must assert at least one state property"
                ));
            }
            if outcome_role
                .as_ref()
                .is_some_and(|role| role.trim().is_empty())
            {
                return Err(format!("{verifier_context} outcome_role must not be empty"));
            }
        }
    }
    Ok(())
}

#[derive(Debug, Clone, Default)]
struct TutorialReviewContext {
    entries_by_id: HashMap<String, TutorialReviewEntry>,
    stale_reasons_by_id: HashMap<String, String>,
    warn_after_months: u32,
    today: Option<(i32, u32, u32)>,
    warnings: Vec<String>,
}

fn tutorial_review_manifest_path_for_manifest(manifest_path: &Path) -> PathBuf {
    manifest_path
        .parent()
        .map(|parent| parent.join("review_manifest.json"))
        .unwrap_or_else(|| PathBuf::from(DEFAULT_TUTORIAL_REVIEW_MANIFEST_PATH))
}

fn tutorial_review_manifest_path_for_source_dir(source_dir: &Path) -> PathBuf {
    source_dir
        .parent()
        .map(|parent| parent.join("review_manifest.json"))
        .unwrap_or_else(|| PathBuf::from(DEFAULT_TUTORIAL_REVIEW_MANIFEST_PATH))
}

fn tutorial_review_entries_for_source_dir(
    source_dir: &Path,
) -> Result<(HashMap<String, TutorialReviewEntry>, u32), String> {
    let review_path = tutorial_review_manifest_path_for_source_dir(source_dir);
    if !review_path.exists() {
        return Ok((HashMap::new(), default_tutorial_review_warn_after_months()));
    }
    let review_manifest = load_tutorial_review_manifest(&review_path)?;
    Ok((
        review_manifest
            .entries
            .into_iter()
            .map(|entry| (entry.tutorial_id.clone(), entry))
            .collect(),
        review_manifest.warn_after_months,
    ))
}

fn tutorial_known_review_ids(
    manifest_path: &Path,
    manifest: &TutorialManifest,
) -> Result<BTreeMap<String, String>, String> {
    let mut known = BTreeMap::new();
    for chapter in &manifest.chapters {
        known.insert(chapter.id.clone(), "generated_chapter".to_string());
    }
    let tutorial_source_dir = tutorial_source_dir_for_manifest(manifest_path);
    if tutorial_source_dir.exists() {
        for unit in load_tutorial_source_units(&tutorial_source_dir)? {
            let kind = if unit.generated_chapter.is_some() {
                "generated_chapter"
            } else {
                "guided_walkthrough"
            };
            known.insert(unit.id, kind.to_string());
        }
    }
    Ok(known)
}

fn tutorial_review_context(
    manifest_path: &Path,
    manifest: &TutorialManifest,
) -> Result<TutorialReviewContext, String> {
    tutorial_review_context_for_date(manifest_path, manifest, current_utc_review_date())
}

fn tutorial_review_context_for_date(
    manifest_path: &Path,
    manifest: &TutorialManifest,
    today: Option<(i32, u32, u32)>,
) -> Result<TutorialReviewContext, String> {
    let review_path = tutorial_review_manifest_path_for_manifest(manifest_path);
    let known = tutorial_known_review_ids(manifest_path, manifest)?;
    if !review_path.exists() {
        return Ok(TutorialReviewContext {
            entries_by_id: HashMap::new(),
            stale_reasons_by_id: HashMap::new(),
            warn_after_months: default_tutorial_review_warn_after_months(),
            today,
            warnings: vec![format!(
                "Tutorial review manifest '{}' is missing; review freshness was not checked",
                display_path(&review_path)
            )],
        });
    }
    let review_manifest = load_tutorial_review_manifest(&review_path)?;
    let mut warnings = Vec::new();
    let mut entries_by_id = HashMap::new();
    for entry in &review_manifest.entries {
        if !known.contains_key(&entry.tutorial_id) {
            warnings.push(format!(
                "Tutorial review manifest '{}' references unknown tutorial id '{}'",
                display_path(&review_path),
                entry.tutorial_id
            ));
        }
        entries_by_id.insert(entry.tutorial_id.clone(), entry.clone());
    }
    for id in known.keys() {
        if !entries_by_id.contains_key(id) {
            warnings.push(format!(
                "Tutorial review manifest '{}' is missing entry for tutorial id '{}'",
                display_path(&review_path),
                id
            ));
        }
    }
    if let Some(today) = today {
        for entry in &review_manifest.entries {
            if let Some(reviewed_at) = entry.human_reviewed_at.as_deref()
                && review_date_is_stale(reviewed_at, today, review_manifest.warn_after_months)
            {
                warnings.push(format!(
                    "Tutorial '{}' human review date {} is older than {} months",
                    entry.tutorial_id, reviewed_at, review_manifest.warn_after_months
                ));
            }
        }
    }
    let stale_reasons_by_id =
        tutorial_review_dependency_stale_reasons(manifest_path, manifest, &entries_by_id)?;
    let mut stale_reason_rows = stale_reasons_by_id.iter().collect::<Vec<_>>();
    stale_reason_rows.sort_by(|left, right| left.0.cmp(right.0));
    for (id, reason) in stale_reason_rows {
        warnings.push(format!(
            "Tutorial '{}' review is stale because {}",
            id, reason
        ));
    }
    Ok(TutorialReviewContext {
        entries_by_id,
        stale_reasons_by_id,
        warn_after_months: review_manifest.warn_after_months,
        today,
        warnings,
    })
}

fn tutorial_review_entry_exempts_execution_failure(entry: Option<&TutorialReviewEntry>) -> bool {
    entry
        .map(|entry| {
            entry.tutorial_status == "deprecated"
                || entry
                    .replaced_by
                    .as_deref()
                    .map(str::trim)
                    .is_some_and(|value| !value.is_empty())
        })
        .unwrap_or(false)
}

fn resolve_input_path(path: &str, repo_root: &Path) -> String {
    let raw = Path::new(path);
    if raw.is_absolute() {
        return display_path(raw);
    }
    display_path(&repo_root.join(raw))
}

fn resolve_digest_pinned_text_input_path(
    path: &str,
    expected_sha256: Option<&str>,
    repo_root: &Path,
    run_dir: &Path,
) -> Result<String, String> {
    let resolved = resolve_input_path(path, repo_root);
    let Some(expected_sha256) = expected_sha256
        .map(str::trim)
        .filter(|value| !value.is_empty())
    else {
        return Ok(resolved);
    };
    let Ok(bytes) = fs::read(&resolved) else {
        return Ok(resolved);
    };
    if crate::digest_utils::sha256_prefixed_bytes(&bytes) == expected_sha256 {
        return Ok(resolved);
    }
    let Ok(text) = std::str::from_utf8(&bytes) else {
        return Ok(resolved);
    };
    let normalized = text.replace("\r\n", "\n");
    if normalized.as_bytes() == bytes.as_slice()
        || crate::digest_utils::sha256_prefixed_bytes(normalized.as_bytes()) != expected_sha256
    {
        return Ok(resolved);
    }

    let file_name = Path::new(&resolved)
        .file_name()
        .map(|value| value.to_string_lossy())
        .unwrap_or_else(|| "digest-pinned-input.json".into());
    let staged_dir = run_dir.join("normalized-inputs");
    fs::create_dir_all(&staged_dir).map_err(|error| {
        format!(
            "Could not create tutorial normalized-input directory '{}': {error}",
            display_path(&staged_dir)
        )
    })?;
    let staged_path = staged_dir.join(format!(
        "{}-{file_name}",
        crate::digest_utils::short_sha256_id("input", &resolved)
    ));
    fs::write(&staged_path, normalized.as_bytes()).map_err(|error| {
        format!(
            "Could not stage line-ending-normalized tutorial input '{}': {error}",
            display_path(&staged_path)
        )
    })?;
    Ok(display_path(&staged_path))
}

fn resolve_output_path(path: &str, run_dir: &Path) -> String {
    let raw = Path::new(path);
    if raw.is_absolute() {
        return display_path(raw);
    }
    display_path(&run_dir.join(raw))
}

fn rewrite_optional_input_path(path: &mut Option<String>, repo_root: &Path) {
    if let Some(value) = path {
        *value = resolve_input_path(value, repo_root);
    }
}

fn rewrite_optional_output_path(path: &mut Option<String>, run_dir: &Path) {
    if let Some(value) = path {
        *value = resolve_output_path(value, run_dir);
    }
}

fn ensure_parent_exists(path: &str) -> Result<(), String> {
    let parent = Path::new(path).parent();
    if let Some(parent) = parent {
        if parent.as_os_str().is_empty() {
            return Ok(());
        }
        fs::create_dir_all(parent).map_err(|e| {
            format!(
                "Could not create output parent '{}': {e}",
                display_path(parent)
            )
        })?;
    }
    Ok(())
}

fn ensure_directory_exists(path: &str) -> Result<(), String> {
    let dir = Path::new(path);
    fs::create_dir_all(dir).map_err(|e| {
        format!(
            "Could not create output directory '{}': {e}",
            display_path(dir)
        )
    })?;
    Ok(())
}

fn rewrite_example_paths_for_execution(
    example: &WorkflowExample,
    repo_root: &Path,
    run_dir: &Path,
) -> Result<WorkflowExample, String> {
    let mut rewritten = example.clone();
    for op in &mut rewritten.workflow.ops {
        if let Operation::LoadFile { path, .. } = op {
            *path = resolve_input_path(path, repo_root);
            continue;
        }
        if let Operation::SaveFile { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::RenderSequenceSvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::RenderFeatureExpertSvg { target, path, .. } = op {
            let isoform_request = match target {
                FeatureExpertTarget::IsoformEvidence { request } => Some(request),
                FeatureExpertTarget::GeneLocusEvidence { request } => {
                    for source_path in &mut request.probe_effect_table_paths {
                        *source_path = resolve_input_path(source_path, repo_root);
                    }
                    Some(&mut request.isoform_evidence)
                }
                _ => None,
            };
            if let Some(request) = isoform_request {
                for source_path in &mut request.probe_evidence_paths {
                    *source_path = resolve_input_path(source_path, repo_root);
                }
                for source_path in &mut request.cdna_est_resource_paths {
                    *source_path = resolve_input_path(source_path, repo_root);
                }
                rewrite_optional_input_path(&mut request.expression_tsv_path, repo_root);
            }
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::PrepareGeneLocusEvidence { request } = op {
            rewrite_optional_input_path(&mut request.ensembl_entry_path, repo_root);
            for track in &mut request.local_tracks {
                track.path = resolve_input_path(&track.path, repo_root);
            }
            if let Some(regulation) = request.ensembl_regulation.as_mut() {
                regulation.interval_index_path =
                    resolve_input_path(&regulation.interval_index_path, repo_root);
                rewrite_optional_input_path(&mut regulation.intervals_path, repo_root);
            }
            request.svg_path = resolve_output_path(&request.svg_path, run_dir);
            ensure_parent_exists(&request.svg_path)?;
            for path in [
                &mut request.png_path,
                &mut request.pdf_path,
                &mut request.display_report_path,
                &mut request.reporter_report_path,
                &mut request.receipt_path,
            ] {
                rewrite_optional_output_path(path, run_dir);
                if let Some(path) = path.as_deref() {
                    ensure_parent_exists(path)?;
                }
            }
            continue;
        }
        if let Operation::ExportGenomicRegionSet { request } = op {
            for path in [
                &mut request.json_path,
                &mut request.bed_path,
                &mut request.manifest_path,
            ] {
                rewrite_optional_output_path(path, run_dir);
                if let Some(path) = path.as_deref() {
                    ensure_parent_exists(path)?;
                }
            }
            continue;
        }
        if let Operation::RenderRnaStructureSvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::RenderLineageSvg { path } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::RenderPoolGelSvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::RenderProteinGelSvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::RenderProteinGelReportsSvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::RenderProteaseDigestGelSvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::RenderProtein2dGelSvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::RenderProtocolCartoonSvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::ExportPrimerDesignReport { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::TestCdnaPcr {
            path,
            svg_path,
            product_gel_svg_path,
            ..
        }
        | Operation::TestCdnaQpcr {
            path,
            svg_path,
            product_gel_svg_path,
            ..
        } = op
        {
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            rewrite_optional_output_path(svg_path, run_dir);
            if let Some(path) = svg_path.as_deref() {
                ensure_parent_exists(path)?;
            }
            rewrite_optional_output_path(product_gel_svg_path, run_dir);
            if let Some(path) = product_gel_svg_path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::TestCdnaQpcrFasta { path, svg_path, .. } = op {
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            rewrite_optional_output_path(svg_path, run_dir);
            if let Some(path) = svg_path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::DesignTranscriptAssayPanel {
            junction_evidence_paths,
            path,
            ..
        } = op
        {
            for source_path in junction_evidence_paths {
                *source_path = resolve_input_path(source_path, repo_root);
            }
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::ComposeGeneTranscriptAssayRoutine { request, path } = op {
            request.isoform_evidence_path = resolve_digest_pinned_text_input_path(
                &request.isoform_evidence_path,
                request.expected_isoform_evidence_sha256.as_deref(),
                repo_root,
                run_dir,
            )?;
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::ExportDnaLadders { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::ExportRnaLadders { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::ExportPool { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::ExportLabAssistantInstructions { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::FindRestrictionSites { path, .. } = op {
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::ScanTfbsHits { path, .. } = op {
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::SummarizeTfbsScoreTracks { path, .. } = op {
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::SummarizeTfbsTrackSimilarity { path, .. } = op {
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::SummarizePromoterCohortComparison {
            catalog_path,
            cache_dir,
            path,
            ..
        } = op
        {
            rewrite_optional_input_path(catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            rewrite_optional_output_path(path, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::PlanRegulatoryFragmentPanel { request, path } = op {
            rewrite_optional_input_path(&mut request.helper_catalog_path, repo_root);
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::PlanPromoterReporterPanel { request, path } = op {
            rewrite_optional_input_path(&mut request.helper_catalog_path, repo_root);
            for member in &mut request.members {
                member.candidate_set_path =
                    resolve_input_path(&member.candidate_set_path, repo_root);
            }
            request.output_dir = resolve_output_path(&request.output_dir, run_dir);
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::RenderTfbsScoreTracksSvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::RenderTfbsScoreTrackCorrelationSvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::SummarizeAlternativePromoterComparison { path, .. } = op {
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::SummarizePromoterEvidenceMatrix { path, .. } = op {
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::SummarizeIsoformPromoterComparison { path, .. }
        | Operation::SummarizePromoterExpressionEvidence { path, .. } = op
        {
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::BuildGeneSetPromoterCohort {
            gene_group_catalog_path,
            genome_catalog_path,
            cache_dir,
            path,
            ..
        } = op
        {
            rewrite_optional_input_path(gene_group_catalog_path, repo_root);
            rewrite_optional_input_path(genome_catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::SummarizePromoterCohortComparison {
            catalog_path,
            cache_dir,
            path,
            ..
        } = op
        {
            rewrite_optional_input_path(catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::ResolveOrthologPromoterCohort {
            ortholog_resource_path,
            genome_catalog_path,
            cache_dir,
            path,
            ..
        } = op
        {
            *ortholog_resource_path = resolve_input_path(ortholog_resource_path, repo_root);
            rewrite_optional_input_path(genome_catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::SummarizeOrthologPromoterComparison {
            cohort_path, path, ..
        } = op
        {
            rewrite_optional_output_path(cohort_path, run_dir);
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::ExportPromoterArtifactManifest { path, .. } = op {
            // Component paths are already manifest-relative (or absolute).
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::PrepareGenome {
            catalog_path,
            cache_dir,
            ..
        } = op
        {
            rewrite_optional_input_path(catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            continue;
        }
        if let Operation::ScreenGenomicRegionHomology { request, path } = op {
            rewrite_optional_input_path(&mut request.catalog_path, repo_root);
            rewrite_optional_output_path(&mut request.cache_dir, run_dir);
            if let Some(dir) = request.cache_dir.as_deref() {
                ensure_directory_exists(dir)?;
            }
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::RenderGenomicRegionHomologySvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::AssessPromoterConservedModules { path, .. } = op {
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::BuildGeneSetPromoterCohort {
            gene_group_catalog_path,
            genome_catalog_path,
            cache_dir,
            path,
            ..
        } = op
        {
            rewrite_optional_input_path(gene_group_catalog_path, repo_root);
            rewrite_optional_input_path(genome_catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            rewrite_optional_output_path(path, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::ResolveOrthologPromoterCohort {
            ortholog_resource_path,
            genome_catalog_path,
            cache_dir,
            path,
            ..
        } = op
        {
            *ortholog_resource_path = resolve_input_path(ortholog_resource_path, repo_root);
            rewrite_optional_input_path(genome_catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            rewrite_optional_output_path(path, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::SummarizeOrthologPromoterComparison {
            cohort_path, path, ..
        } = op
        {
            rewrite_optional_output_path(cohort_path, run_dir);
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::ExtractGenomeRegion {
            catalog_path,
            cache_dir,
            ..
        } = op
        {
            rewrite_optional_input_path(catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            continue;
        }
        if let Operation::ExtractGenomeGene {
            catalog_path,
            cache_dir,
            ..
        } = op
        {
            rewrite_optional_input_path(catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            continue;
        }
        if let Operation::ExtendGenomeAnchor {
            catalog_path,
            cache_dir,
            ..
        } = op
        {
            rewrite_optional_input_path(catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            continue;
        }
        if let Operation::ListCutRunDatasets { catalog_path, .. } = op {
            rewrite_optional_input_path(catalog_path, repo_root);
            continue;
        }
        if let Operation::ShowCutRunDatasetStatus {
            catalog_path,
            cache_dir,
            ..
        } = op
        {
            rewrite_optional_input_path(catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            continue;
        }
        if let Operation::PrepareCutRunDataset {
            catalog_path,
            cache_dir,
            ..
        }
        | Operation::ProjectCutRunDataset {
            catalog_path,
            cache_dir,
            ..
        } = op
        {
            rewrite_optional_input_path(catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            continue;
        }
        if let Operation::InterpretCutRunReads {
            input_r1_path,
            input_r2_path,
            catalog_path,
            cache_dir,
            checkpoint_path,
            ..
        } = op
        {
            rewrite_optional_input_path(input_r1_path, repo_root);
            rewrite_optional_input_path(input_r2_path, repo_root);
            rewrite_optional_input_path(catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            rewrite_optional_output_path(checkpoint_path, run_dir);
            if let Some(path) = checkpoint_path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::InspectCutRunRegulatorySupport {
            catalog_path,
            cache_dir,
            path,
            ..
        } = op
        {
            rewrite_optional_input_path(catalog_path, repo_root);
            rewrite_optional_output_path(cache_dir, run_dir);
            if let Some(dir) = cache_dir {
                ensure_directory_exists(dir)?;
            }
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::ExportCutRunReadCoverage { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::ImportGenomeBedTrack { path, .. } = op {
            *path = resolve_input_path(path, repo_root);
            continue;
        }
        if let Operation::ImportGenomeBigWigTrack { path, .. } = op {
            *path = resolve_input_path(path, repo_root);
            continue;
        }
        if let Operation::ImportGenomeVcfTrack { path, .. } = op {
            *path = resolve_input_path(path, repo_root);
            continue;
        }
        if let Operation::ProjectMicroarrayTrack { manifest_path, .. } = op {
            *manifest_path = resolve_input_path(manifest_path, repo_root);
            continue;
        }
        if let Operation::QueryRepeatOverlaps {
            rmsk_index_path,
            path,
            ..
        }
        | Operation::MaterializeRepeatFeatures {
            rmsk_index_path,
            path,
            ..
        } = op
        {
            *rmsk_index_path = resolve_input_path(rmsk_index_path, repo_root);
            rewrite_optional_output_path(path, run_dir);
            if let Some(path) = path.as_deref() {
                ensure_parent_exists(path)?;
            }
            continue;
        }
        if let Operation::ImportIsoformPanel { panel_path, .. } = op {
            *panel_path = resolve_input_path(panel_path, repo_root);
            continue;
        }
        if let Operation::ExportGuideOligos { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::ExportGuideProtocolText { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
        if let Operation::RenderIsoformArchitectureSvg { path, .. } = op {
            *path = resolve_output_path(path, run_dir);
            ensure_parent_exists(path)?;
            continue;
        }
    }
    Ok(rewritten)
}

fn run_example_workflow_in_dir(
    example: &WorkflowExample,
    repo_root: &Path,
    run_dir: &Path,
) -> Result<(), String> {
    let rewritten = rewrite_example_paths_for_execution(example, repo_root, run_dir)?;
    let mut engine = GentleEngine::from_state(ProjectState::default());
    engine
        .apply_workflow(rewritten.workflow)
        .map(|_| ())
        .map_err(|e| format!("Workflow example '{}' failed: {e}", example.id))
}

fn validate_relative_output_path(path: &str) -> Result<PathBuf, String> {
    let as_path = Path::new(path);
    if as_path.is_absolute() {
        return Err(format!("retain_outputs entry '{}' must be relative", path));
    }
    for component in as_path.components() {
        if matches!(component, std::path::Component::ParentDir) {
            return Err(format!(
                "retain_outputs entry '{}' must not contain '..'",
                path
            ));
        }
    }
    Ok(as_path.to_path_buf())
}

// The engine records canonical local paths. Publish only declared tutorial
// annotations relative to the checkout, without reserializing the whole report.
fn tutorial_annotation_paths(repo_root: &Path, required: &[String]) -> Vec<(String, String)> {
    let field = |path: String| format!("\"annotation_source\": {}", Value::String(path));
    required
        .iter()
        .filter(|file| file.ends_with(".gtf"))
        .filter_map(|file| {
            let relative = validate_relative_output_path(file).ok()?;
            let source = fs::canonicalize(repo_root.join(&relative)).ok()?;
            let portable = Path::new(".").join(&relative);
            Some((field(source.to_str()?.to_owned()), field(display_path(&portable))))
        })
        .collect()
}

fn copy_file(src: &Path, dst: &Path, annotations: &[(String, String)]) -> Result<(), String> {
    if let Some(parent) = dst.parent() {
        fs::create_dir_all(parent)
            .map_err(|e| format!("Could not create '{}': {e}", display_path(parent)))?;
    }
    let bytes =
        fs::read(src).map_err(|e| format!("Could not read '{}': {e}", display_path(src)))?;
    if let Ok(text) = std::str::from_utf8(&bytes) {
        let mut normalized = normalize_retained_tutorial_artifact_text(text);
        if src.extension().is_some_and(|ext| ext == "json") {
            for (source, portable) in annotations {
                normalized = normalized.replace(source, portable);
            }
        }
        fs::write(dst, normalized).map_err(|e| {
            format!(
                "Could not write normalized retained artifact '{}' to '{}': {e}",
                display_path(src),
                display_path(dst)
            )
        })?;
    } else {
        fs::write(dst, bytes).map_err(|e| {
            format!(
                "Could not copy '{}' to '{}': {e}",
                display_path(src),
                display_path(dst)
            )
        })?;
    }
    Ok(())
}

fn normalize_retained_tutorial_artifact_text(text: &str) -> String {
    let mut lines = text
        .lines()
        .map(|line| {
            if let Some(prefix) = line.strip_suffix('\r') {
                format!("{}\r", normalize_retained_tutorial_artifact_line(prefix))
            } else {
                normalize_retained_tutorial_artifact_line(line)
            }
        })
        .collect::<Vec<_>>();
    while lines.last().is_some_and(|line| line.trim().is_empty()) {
        lines.pop();
    }
    lines.join("\n") + if text.ends_with('\n') { "\n" } else { "" }
}

fn normalize_retained_tutorial_artifact_line(line: &str) -> String {
    if line.contains("\"generated_at_unix_ms\":") {
        let mut normalized = String::new();
        let mut replaced = false;
        for (idx, part) in line.split("\"generated_at_unix_ms\":").enumerate() {
            if idx == 0 {
                normalized.push_str(part);
                continue;
            }
            normalized.push_str("\"generated_at_unix_ms\":");
            let trimmed_start = part.len() - part.trim_start().len();
            normalized.push_str(&part[..trimmed_start]);
            normalized.push('0');
            let rest = &part[trimmed_start..];
            let suffix_start = rest
                .find(|ch: char| !ch.is_ascii_digit())
                .unwrap_or(rest.len());
            normalized.push_str(&rest[suffix_start..]);
            replaced = true;
        }
        if replaced {
            return normalized;
        }
    }
    if let Some(prefix) = line.strip_prefix("- Generated (Unix ms): `")
        && let Some((_, suffix)) = prefix.split_once('`')
    {
        return format!("- Generated (Unix ms): `0`{suffix}");
    }
    line.to_string()
}

fn copy_directory_recursive(
    src: &Path,
    dst: &Path,
    annotations: &[(String, String)],
) -> Result<(), String> {
    fs::create_dir_all(dst)
        .map_err(|e| format!("Could not create '{}': {e}", display_path(dst)))?;
    let mut entries = vec![];
    for entry in
        fs::read_dir(src).map_err(|e| format!("Could not read '{}': {e}", display_path(src)))?
    {
        let entry = entry.map_err(|e| format!("Could not read directory entry: {e}"))?;
        entries.push(entry.path());
    }
    entries.sort();
    for path in entries {
        let name = path.file_name().ok_or_else(|| {
            format!(
                "Could not determine file name while copying '{}'",
                display_path(&path)
            )
        })?;
        let target = dst.join(name);
        if path.is_dir() {
            copy_directory_recursive(&path, &target, annotations)?;
        } else if path.is_file() {
            copy_file(&path, &target, annotations)?;
        }
    }
    Ok(())
}

fn copy_retained_output(
    chapter: &TutorialChapter,
    run_dir: &Path,
    output_dir: &Path,
    retain_output: &str,
    annotations: &[(String, String)],
) -> Result<String, String> {
    let relative = validate_relative_output_path(retain_output)?;
    let source = run_dir.join(&relative);
    if !source.exists() {
        return Err(format!(
            "Tutorial chapter '{}' expected retained output '{}' in run directory, but it was not created",
            chapter.id, retain_output
        ));
    }
    let chapter_slug = markdown_file_stem(&chapter.id);
    let destination_relative = Path::new("artifacts").join(chapter_slug).join(&relative);
    let destination = output_dir.join(&destination_relative);
    if source.is_dir() {
        copy_directory_recursive(&source, &destination, annotations)?;
    } else {
        copy_file(&source, &destination, annotations)?;
    }
    Ok(display_path(&destination_relative))
}

fn sorted_manifest_chapters(manifest: &TutorialManifest) -> Vec<TutorialChapter> {
    let mut chapters = manifest.chapters.clone();
    chapters.sort_by(|a, b| a.order.cmp(&b.order).then_with(|| a.id.cmp(&b.id)));
    chapters
}

fn tutorial_chapter_lookup(chapters: &[TutorialChapter]) -> HashMap<String, TutorialChapter> {
    chapters
        .iter()
        .map(|chapter| (chapter.id.clone(), chapter.clone()))
        .collect()
}

fn chapter_markdown_filename_from_parts(
    order: usize,
    id: &str,
    decimal_id: Option<&str>,
) -> String {
    if let Some(decimal_id) = decimal_id.map(str::trim).filter(|value| !value.is_empty()) {
        return format!(
            "{}_{}.md",
            decimal_id.replace('.', "-"),
            markdown_file_stem(id)
        );
    }
    format!("{:02}_{}.md", order, markdown_file_stem(id))
}

fn markdown_path_for_chapter(chapter: &TutorialChapter) -> String {
    chapter_markdown_filename_from_parts(chapter.order, &chapter.id, chapter.decimal_id.as_deref())
}

fn yaml_double_quote(value: &str) -> String {
    format!("\"{}\"", value.replace('\\', "\\\\").replace('"', "\\\""))
}

fn normalize_markdown_one_line(value: &str) -> String {
    value.split_whitespace().collect::<Vec<_>>().join(" ")
}

fn truncate_markdown_one_line(value: &str, max_chars: usize) -> String {
    let normalized = normalize_markdown_one_line(value);
    if normalized.chars().count() <= max_chars {
        return normalized;
    }
    let keep = max_chars.saturating_sub(3);
    let mut truncated = normalized.chars().take(keep).collect::<String>();
    truncated.push_str("...");
    truncated
}

fn truncate_at_a_glance_step(value: &str) -> String {
    normalize_markdown_one_line(&value.replace('`', ""))
}

fn markdown_inline_code(value: &str) -> String {
    format!("`{}`", value.replace('`', "'"))
}

fn retained_artifact_extension(path: &str) -> String {
    Path::new(path)
        .extension()
        .and_then(|ext| ext.to_str())
        .unwrap_or_default()
        .to_ascii_lowercase()
}

fn retained_artifact_file_name(path: &str) -> String {
    Path::new(path)
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or(path)
        .to_string()
}

fn retained_artifact_render_rank(path: &str) -> usize {
    match retained_artifact_extension(path).as_str() {
        "svg" => 0,
        "png" => 1,
        "json" => 2,
        "csv" => 3,
        "txt" | "md" => 4,
        _ => 5,
    }
}

fn retained_artifact_preview(path: &Path) -> Option<String> {
    let text = fs::read_to_string(path).ok()?;
    let extension = path
        .extension()
        .and_then(|ext| ext.to_str())
        .unwrap_or_default()
        .to_ascii_lowercase();
    if extension == "json"
        && let Ok(value) = serde_json::from_str::<serde_json::Value>(&text)
        && let Some(schema) = value.get("schema").and_then(|schema| schema.as_str())
    {
        return Some(format!("schema: {}", markdown_inline_code(schema)));
    }
    let first_line = text.lines().find(|line| !line.trim().is_empty())?.trim();
    if first_line.is_empty() {
        return None;
    }
    Some(markdown_inline_code(&truncate_markdown_one_line(
        first_line, 120,
    )))
}

fn decode_basic_xml_entities(text: &str) -> String {
    text.replace("&lt;", "<")
        .replace("&gt;", ">")
        .replace("&quot;", "\"")
        .replace("&apos;", "'")
        .replace("&amp;", "&")
}

fn retained_svg_text_preview(path: &Path) -> Option<String> {
    let text = fs::read_to_string(path).ok()?;
    let mut labels = Vec::new();
    let mut search_start = 0usize;
    while let Some(relative_text_start) = text[search_start..].find("<text") {
        let text_start = search_start + relative_text_start;
        let Some(tag_close_relative) = text[text_start..].find('>') else {
            break;
        };
        let tag = &text[text_start..text_start + tag_close_relative + 1];
        let value_start = text_start + tag_close_relative + 1;
        let Some(value_end_relative) = text[value_start..].find("</text>") else {
            search_start = value_start;
            continue;
        };
        let value_end = value_start + value_end_relative;
        if tag.contains("tfbs-score-track-logo-letter") {
            search_start = value_end + "</text>".len();
            continue;
        }
        let label = decode_basic_xml_entities(text[value_start..value_end].trim());
        let label = label.split_whitespace().collect::<Vec<_>>().join(" ");
        if !label.is_empty()
            && !matches!(label.as_str(), "A" | "C" | "G" | "T")
            && !labels
                .iter()
                .any(|existing: &String| existing.eq_ignore_ascii_case(&label))
        {
            labels.push(label);
        }
        if labels.len() >= 8 {
            break;
        }
        search_start = value_end + "</text>".len();
    }
    if labels.is_empty() {
        return None;
    }
    Some(markdown_inline_code(&truncate_markdown_one_line(
        &labels.join(" | "),
        180,
    )))
}

fn render_tutorial_front_matter(
    chapter: &TutorialChapter,
    loaded: &LoadedWorkflowExample,
    source_path: &str,
    executed: bool,
    review_entry: Option<&TutorialReviewEntry>,
    review_stale_reason: Option<&str>,
    generated_artifact_dir: &str,
) -> String {
    let mut out = String::new();
    out.push_str("---\n");
    out.push_str("chapter_id: ");
    out.push_str(&yaml_double_quote(&chapter.id));
    out.push('\n');
    out.push_str("title: ");
    out.push_str(&yaml_double_quote(&chapter.title));
    out.push('\n');
    out.push_str("tier: ");
    out.push_str(&yaml_double_quote(chapter.tier.as_str()));
    out.push('\n');
    out.push_str("example_id: ");
    out.push_str(&yaml_double_quote(&chapter.example_id));
    out.push('\n');
    out.push_str("source_example: ");
    out.push_str(&yaml_double_quote(source_path));
    out.push('\n');
    out.push_str("example_test_mode: ");
    out.push_str(&yaml_double_quote(loaded.example.test_mode.as_str()));
    out.push('\n');
    out.push_str("executed_during_generation: ");
    out.push_str(if executed { "true" } else { "false" });
    out.push('\n');
    out.push_str("automated_status: ");
    out.push_str(&yaml_double_quote(&tutorial_automated_status(
        chapter, executed,
    )));
    out.push('\n');
    out.push_str("review_status: ");
    out.push_str(&yaml_double_quote(&tutorial_review_status(review_entry)));
    out.push('\n');
    out.push_str("review_stale: ");
    let review_projection = tutorial_review_projection(
        review_entry,
        current_utc_review_date(),
        default_tutorial_review_warn_after_months(),
        review_stale_reason.map(str::to_string),
    );
    out.push_str(if review_projection.stale {
        "true"
    } else {
        "false"
    });
    out.push('\n');
    push_yaml_optional_string(
        &mut out,
        "codex_reviewed_at",
        review_entry.and_then(|entry| entry.codex_reviewed_at.as_deref()),
    );
    push_yaml_optional_string(
        &mut out,
        "human_reviewed_at",
        review_entry.and_then(|entry| entry.human_reviewed_at.as_deref()),
    );
    push_yaml_optional_string(
        &mut out,
        "human_reviewer",
        review_entry.and_then(|entry| entry.human_reviewer.as_deref()),
    );
    push_yaml_optional_string(
        &mut out,
        "review_stale_reason",
        review_projection.stale_reason.as_deref(),
    );
    push_yaml_optional_string(
        &mut out,
        "review_issue_template",
        review_projection.issue_template.as_deref(),
    );
    push_yaml_optional_string(
        &mut out,
        "review_issue_template_path",
        review_projection.issue_template_path.as_deref(),
    );
    out.push_str("generated_artifact_dir: ");
    out.push_str(&yaml_double_quote(generated_artifact_dir));
    out.push('\n');
    out.push_str("---\n\n");
    out
}

fn push_yaml_optional_string(out: &mut String, key: &str, value: Option<&str>) {
    out.push_str(key);
    out.push_str(": ");
    if let Some(value) = value {
        out.push_str(&yaml_double_quote(value));
    } else {
        out.push_str("null");
    }
    out.push('\n');
}

fn tutorial_automated_status(chapter: &TutorialChapter, executed: bool) -> String {
    if executed {
        "passing".to_string()
    } else if chapter.tier == TutorialTier::Online {
        "skipped_online".to_string()
    } else {
        "skipped".to_string()
    }
}

fn tutorial_review_status(entry: Option<&TutorialReviewEntry>) -> String {
    let Some(entry) = entry else {
        return "missing_review_manifest_entry".to_string();
    };
    if entry.tutorial_status == "deprecated" {
        return "deprecated".to_string();
    }
    if entry
        .replaced_by
        .as_deref()
        .map(str::trim)
        .is_some_and(|value| !value.is_empty())
    {
        return "replaced".to_string();
    }
    if entry
        .human_reviewed_at
        .as_deref()
        .map(str::trim)
        .is_some_and(|value| !value.is_empty())
    {
        return "human_reviewed".to_string();
    }
    if entry
        .codex_reviewed_at
        .as_deref()
        .map(str::trim)
        .is_some_and(|value| !value.is_empty())
    {
        return "codex_reviewed".to_string();
    }
    "unreviewed".to_string()
}

fn tutorial_review_projection(
    entry: Option<&TutorialReviewEntry>,
    today: Option<(i32, u32, u32)>,
    warn_after_months: u32,
    dependency_stale_reason: Option<String>,
) -> TutorialReviewProjection {
    let status = tutorial_review_status(entry);
    let age_stale_reason = entry
        .and_then(|entry| entry.human_reviewed_at.as_deref())
        .zip(today)
        .and_then(|(reviewed_at, today)| {
            review_date_is_stale(reviewed_at, today, warn_after_months).then(|| {
                format!(
                    "human review date {} is older than {} months",
                    reviewed_at, warn_after_months
                )
            })
        });
    let stale_reason = dependency_stale_reason.or(age_stale_reason);
    let stale = stale_reason.is_some();
    let issue_template_path =
        tutorial_review_issue_template_for_projection(&status, stale_reason.as_deref());
    TutorialReviewProjection {
        status,
        codex_reviewed_at: entry.and_then(|entry| entry.codex_reviewed_at.clone()),
        human_reviewed_at: entry.and_then(|entry| entry.human_reviewed_at.clone()),
        human_reviewer: entry.and_then(|entry| entry.human_reviewer.clone()),
        stale,
        stale_reason,
        issue_template: issue_template_path
            .map(tutorial_issue_template_name)
            .map(str::to_string),
        issue_template_path: issue_template_path.map(str::to_string),
    }
}

fn tutorial_review_issue_template_for_projection(
    status: &str,
    stale_reason: Option<&str>,
) -> Option<&'static str> {
    if matches!(status, "deprecated" | "replaced") {
        return None;
    }
    if let Some(reason) = stale_reason {
        let lower = reason.to_ascii_lowercase();
        if lower.contains("declared graphic")
            || lower.contains(".svg")
            || lower.contains(".png")
            || lower.contains(".jpg")
            || lower.contains(".jpeg")
        {
            return Some(TUTORIAL_ARTIFACT_ISSUE_TEMPLATE_PATH);
        }
        return Some(TUTORIAL_CONFUSION_ISSUE_TEMPLATE_PATH);
    }
    if matches!(status, "unreviewed" | "missing_review_manifest_entry") {
        return Some(TUTORIAL_CONFUSION_ISSUE_TEMPLATE_PATH);
    }
    None
}

fn tutorial_review_badge_markdown(
    status: &str,
    stale: bool,
    codex_reviewed_at: Option<&str>,
    human_reviewed_at: Option<&str>,
    human_reviewer: Option<&str>,
    issue_template_path: Option<&str>,
    issue_link_prefix: &str,
) -> String {
    let mut badge = format!("review `{status}`");
    if stale {
        badge.push_str(" `stale`");
    }
    if let Some(human_reviewed_at) = human_reviewed_at
        .map(str::trim)
        .filter(|value| !value.is_empty())
    {
        badge.push_str(" - human ");
        badge.push_str(human_reviewed_at);
        if let Some(reviewer) = human_reviewer
            .map(str::trim)
            .filter(|value| !value.is_empty())
        {
            badge.push_str(" by ");
            badge.push_str(reviewer);
        }
    } else if let Some(codex_reviewed_at) = codex_reviewed_at
        .map(str::trim)
        .filter(|value| !value.is_empty())
    {
        badge.push_str(" - codex ");
        badge.push_str(codex_reviewed_at);
    }
    if let Some(path) = issue_template_path
        .map(str::trim)
        .filter(|value| !value.is_empty())
    {
        badge.push_str(" - [file feedback](");
        badge.push_str(issue_link_prefix);
        badge.push_str(path);
        badge.push(')');
    }
    badge
}

pub fn tutorial_review_badge_label(
    status: Option<&str>,
    stale: bool,
    codex_reviewed_at: Option<&str>,
    human_reviewed_at: Option<&str>,
    human_reviewer: Option<&str>,
) -> String {
    let status = status
        .map(str::trim)
        .filter(|value| !value.is_empty())
        .unwrap_or("missing_review_manifest_entry");
    let mut badge = format!("review: {status}");
    if stale {
        badge.push_str(", stale");
    }
    if let Some(human_reviewed_at) = human_reviewed_at
        .map(str::trim)
        .filter(|value| !value.is_empty())
    {
        badge.push_str(", human ");
        badge.push_str(human_reviewed_at);
        if let Some(reviewer) = human_reviewer
            .map(str::trim)
            .filter(|value| !value.is_empty())
        {
            badge.push_str(" by ");
            badge.push_str(reviewer);
        }
    } else if let Some(codex_reviewed_at) = codex_reviewed_at
        .map(str::trim)
        .filter(|value| !value.is_empty())
    {
        badge.push_str(", codex ");
        badge.push_str(codex_reviewed_at);
    }
    badge
}

pub fn build_tutorial_feedback_context_text(
    entry: &TutorialCatalogEntry,
    manifest: Option<&TutorialManifest>,
    review_manifest: Option<&TutorialReviewManifest>,
    tutorial_source_dir: &Path,
    generated_output_dir: &Path,
    workflow_example_dir: &Path,
    current_search_section: Option<&str>,
    gentle_version: &str,
    platform: &str,
) -> String {
    let review_by_id = review_manifest
        .map(|manifest| {
            manifest
                .entries
                .iter()
                .map(|entry| (entry.tutorial_id.as_str(), entry))
                .collect::<HashMap<_, _>>()
        })
        .unwrap_or_default();
    let review_entry = review_by_id.get(entry.id.as_str()).copied();
    let chapter = manifest.and_then(|manifest| {
        manifest
            .chapters
            .iter()
            .find(|chapter| chapter.id == entry.id)
    });
    let source_json = tutorial_source_path_for_id_lossy(tutorial_source_dir, &entry.id);
    let workflow_path = chapter
        .map(|chapter| {
            workflow_example_path_for_id_lossy(workflow_example_dir, &chapter.example_id)
        })
        .unwrap_or_else(|| "not applicable".to_string());
    let generated_artifact_dir = chapter
        .map(|chapter| {
            display_path(
                &generated_output_dir
                    .join("artifacts")
                    .join(markdown_file_stem(&chapter.id)),
            )
        })
        .unwrap_or_else(|| "not applicable".to_string());
    let tutorial_kind = chapter
        .map(|_| "generated_chapter")
        .unwrap_or("hand_written_or_reference");
    let mut out = String::new();
    out.push_str("Tutorial feedback context\n");
    out.push_str("-------------------------\n");
    out.push_str("Tutorial title: ");
    out.push_str(&entry.title);
    out.push('\n');
    out.push_str("Tutorial id: ");
    out.push_str(&entry.id);
    out.push('\n');
    out.push_str("Tutorial kind: ");
    out.push_str(tutorial_kind);
    out.push('\n');
    out.push_str("Catalog path: ");
    out.push_str(&entry.path);
    out.push('\n');
    out.push_str("Catalog source: ");
    out.push_str(&entry.source);
    out.push('\n');
    out.push_str("Current search section: ");
    out.push_str(
        current_search_section
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .unwrap_or("none"),
    );
    out.push('\n');
    out.push_str("GENtle version: ");
    out.push_str(gentle_version);
    out.push('\n');
    out.push_str("Platform: ");
    out.push_str(platform);
    out.push('\n');
    out.push_str("Source JSON path: ");
    out.push_str(&source_json);
    out.push('\n');
    out.push_str("Workflow path: ");
    out.push_str(&workflow_path);
    out.push('\n');
    out.push_str("Generated artifact dir: ");
    out.push_str(&generated_artifact_dir);
    out.push('\n');
    out.push_str("Review status: ");
    out.push_str(&tutorial_review_status(review_entry));
    out.push('\n');
    out.push_str("Review stale: ");
    out.push_str(if entry.review_stale { "yes" } else { "no" });
    out.push('\n');
    out.push_str("Review stale reason: ");
    out.push_str(
        entry
            .review_stale_reason
            .as_deref()
            .unwrap_or("not recorded"),
    );
    out.push('\n');
    out.push_str("Suggested issue template: ");
    out.push_str(
        entry
            .review_issue_template_path
            .as_deref()
            .unwrap_or("not recorded"),
    );
    out.push('\n');
    out.push_str("Codex reviewed at: ");
    out.push_str(
        review_entry
            .and_then(|entry| entry.codex_reviewed_at.as_deref())
            .unwrap_or("not recorded"),
    );
    out.push('\n');
    out.push_str("Human reviewed at: ");
    out.push_str(
        review_entry
            .and_then(|entry| entry.human_reviewed_at.as_deref())
            .unwrap_or("not recorded"),
    );
    out.push('\n');
    out.push_str("Interface used: GUI / CLI / Agent Assistant / ClawBio\n");
    out.push_str("Step reached:\n");
    out.push_str("Expected vs. actual:\n");
    out
}

fn render_tutorial_concepts_compact(
    chapter: &TutorialChapter,
    concept_by_id: &HashMap<String, TutorialConcept>,
) -> Result<String, String> {
    let mut out = String::new();
    out.push_str("\n## Applied Concepts\n\n");
    for concept_id in &chapter.concepts {
        let concept = concept_by_id.get(concept_id).ok_or_else(|| {
            format!(
                "Tutorial chapter '{}' references unknown concept id '{}'",
                chapter.id, concept_id
            )
        })?;
        out.push_str("- **");
        out.push_str(concept.name.trim());
        out.push_str("** (`");
        out.push_str(concept.id.trim());
        out.push_str("`): ");
        if concept.description.trim().is_empty() {
            out.push_str("No description provided.");
        } else {
            out.push_str(concept.description.trim());
        }
        out.push('\n');
    }
    Ok(out)
}

fn render_tutorial_parameters_that_matter(chapter: &TutorialChapter) -> String {
    let mut out = String::new();
    out.push_str("\n## Parameters That Matter\n\n");
    if chapter.parameter_notes.is_empty() {
        out.push_str("- This chapter intentionally avoids additional command options; run the canonical workflow unchanged.\n");
        return out;
    }
    for note in &chapter.parameter_notes {
        out.push_str("- `");
        out.push_str(note.parameter.trim());
        out.push('`');
        if !note.where_used.trim().is_empty() {
            out.push_str(" (where used: ");
            out.push_str(note.where_used.trim());
            out.push(')');
        }
        out.push('\n');
        if !note.why_it_matters.trim().is_empty() {
            out.push_str("  - Why it matters: ");
            out.push_str(note.why_it_matters.trim());
            out.push('\n');
        }
        if !note.how_to_derive.trim().is_empty() {
            out.push_str("  - How to derive it: ");
            out.push_str(note.how_to_derive.trim());
            out.push('\n');
        }
        if !note.omit_when.trim().is_empty() {
            out.push_str("  - Omit when: ");
            out.push_str(note.omit_when.trim());
            out.push('\n');
        }
    }
    out
}

fn render_tutorial_at_a_glance(chapter: &TutorialChapter) -> String {
    if chapter.gui_steps.len() < 4 {
        return String::new();
    }
    let mut out = String::new();
    out.push_str("\n## At a Glance\n\n");
    for (idx, step) in chapter.gui_steps.iter().enumerate() {
        out.push_str(&format!(
            "{}. {}\n",
            idx + 1,
            truncate_at_a_glance_step(step)
        ));
    }
    out
}

fn render_tutorial_prerequisites(
    chapter: &TutorialChapter,
    chapter_by_id: &HashMap<String, TutorialChapter>,
) -> Result<String, String> {
    if chapter.prerequisites.is_empty() {
        return Ok(String::new());
    }
    let mut out = String::new();
    out.push_str("\n**Prerequisites:** Read ");
    for (idx, prerequisite_id) in chapter.prerequisites.iter().enumerate() {
        let prerequisite = chapter_by_id.get(prerequisite_id).ok_or_else(|| {
            format!(
                "Tutorial chapter '{}' references unknown prerequisite '{}'",
                chapter.id, prerequisite_id
            )
        })?;
        if idx > 0 {
            out.push_str(", ");
        }
        out.push('[');
        out.push_str(&chapter_link_label(prerequisite));
        out.push_str("](");
        out.push_str(&chapter_link_target(prerequisite, false));
        out.push(')');
    }
    out.push_str(" first.");
    out.push('\n');
    Ok(out)
}

fn render_tutorial_local_execution_note(chapter: &TutorialChapter) -> String {
    let Some(note) = &chapter.local_execution_note else {
        return String::new();
    };
    let note = note.trim();
    if note.is_empty() {
        return String::new();
    }
    let mut out = String::new();
    out.push_str("\n> **How to Run This Locally**\n");
    for line in note.lines() {
        out.push_str("> ");
        out.push_str(line.trim());
        out.push('\n');
    }
    out
}

fn guided_walkthrough_target_from_generated_chapter(guide_path: &str) -> String {
    let guide_path = guide_path.trim();
    guide_path
        .strip_prefix("docs/tutorial/")
        .map(|relative| format!("../../{relative}"))
        .unwrap_or_else(|| guide_path.to_string())
}

fn render_tutorial_guided_walkthrough_see_also(chapter: &TutorialChapter) -> String {
    let Some(guide_path) = &chapter.guide_path else {
        return String::new();
    };
    let guide_path = guide_path.trim();
    if guide_path.is_empty() {
        return String::new();
    }
    let mut out = String::new();
    out.push_str("\nSee also: guided walkthrough [");
    out.push_str(guide_path);
    out.push_str("](");
    out.push_str(&guided_walkthrough_target_from_generated_chapter(
        guide_path,
    ));
    out.push_str("). Use that page first when you want a human-led path; this chapter is the executable reference.\n");
    out
}

fn tutorial_step_at(steps: &[String], idx: usize) -> Option<&str> {
    steps
        .get(idx)
        .map(|step| step.trim())
        .filter(|step| !step.is_empty())
}

fn tutorial_step_heading(chapter: &TutorialChapter, idx: usize, gui_step: &str) -> String {
    if let Some(title) = tutorial_step_at(&chapter.step_titles, idx) {
        return title.trim_end_matches('.').to_string();
    }
    let normalized = normalize_markdown_one_line(&gui_step.replace('`', ""));
    // Punctuation can belong to accessions, paths or coordinates. Only an
    // explicit step title may abbreviate the source instruction.
    let mut heading = normalized.trim_end_matches('.').to_string();
    if let Some(first) = heading.get_mut(0..1) {
        first.make_ascii_uppercase();
    }
    heading
}

fn tutorial_agent_step(chapter: &TutorialChapter, idx: usize, gui_step: &str) -> String {
    tutorial_step_at(&chapter.agent_steps, idx)
        .map(ToOwned::to_owned)
        .unwrap_or_else(|| {
            format!(
                "In the current GENtle project, help me perform this tutorial step: {} Show the exact GENtle operation or command and its expected result for my review. State any missing input. Do not execute it until I approve.",
                gui_step.trim()
            )
        })
}

fn tutorial_cli_for_reader(command: &str) -> String {
    command
        .replace("cargo run --bin gentle_cli -- ", "gentle_cli ")
        .replace("cargo run -q --bin gentle_cli -- ", "gentle_cli ")
}

fn tutorial_chapter_has_complete_cli_steps(chapter: &TutorialChapter) -> bool {
    !chapter.gui_steps.is_empty()
        && chapter
            .gui_steps
            .iter()
            .enumerate()
            .all(|(idx, _)| tutorial_step_at(&chapter.cli_steps, idx).is_some())
}

fn tutorial_graphic_link_target(graphic: &TutorialGraphic) -> String {
    let path = graphic.path.trim();
    if let Some(relative) = path.strip_prefix("docs/tutorial/generated/") {
        return format!("../{relative}");
    }
    if let Some(relative) = path.strip_prefix("docs/tutorial/") {
        return format!("../../{relative}");
    }
    if let Some(relative) = path.strip_prefix("docs/") {
        return format!("../../../{relative}");
    }
    path.to_string()
}

fn tutorial_graphic_output_path(graphic: &TutorialGraphic, output_dir: &Path) -> PathBuf {
    let path = graphic.path.trim();
    if let Some(relative) = path.strip_prefix("docs/tutorial/generated/") {
        return output_dir.join(relative);
    }
    PathBuf::from(path)
}

fn tutorial_generated_graphic_artifact_relative(graphic: &TutorialGraphic) -> Option<String> {
    graphic
        .path
        .trim()
        .strip_prefix("docs/tutorial/generated/")
        .map(ToOwned::to_owned)
}

fn render_tutorial_inline_graphic(graphic: &TutorialGraphic, output_dir: &Path) -> String {
    let mut out = String::new();
    let caption = graphic.caption.trim();
    let target = tutorial_graphic_link_target(graphic);
    let graphic_path = tutorial_graphic_output_path(graphic, output_dir);
    out.push_str("![");
    out.push_str(caption);
    out.push_str("](");
    out.push_str(&target);
    out.push_str(")\n\n");
    out.push_str("*Figure: ");
    out.push_str(caption);
    if let Some(command) = graphic
        .regen_command
        .as_deref()
        .map(str::trim)
        .filter(|v| !v.is_empty())
    {
        out.push_str(" Regenerate with `");
        out.push_str(command);
        out.push_str("`.");
    }
    if let Some(capture_date) = graphic
        .capture_date
        .as_deref()
        .map(str::trim)
        .filter(|v| !v.is_empty())
    {
        out.push_str(" Screenshot captured ");
        out.push_str(capture_date);
        out.push('.');
    }
    out.push_str("*\n\n");
    if graphic.kind.trim() == "generated"
        && retained_artifact_extension(&graphic.path) == "svg"
        && let Some(preview) = retained_svg_text_preview(&graphic_path)
    {
        out.push_str("> SVG text labels: ");
        out.push_str(&preview);
        out.push_str(". If the embedded preview omits text in the GUI, open the linked SVG or use these labels as the figure legend.\n\n");
    }
    out
}

fn render_tutorial_step_graphics(
    chapter: &TutorialChapter,
    step_number: usize,
    output_dir: &Path,
) -> String {
    let mut graphics = chapter
        .graphics
        .iter()
        .filter(|graphic| graphic.illustrates_step == step_number)
        .collect::<Vec<_>>();
    graphics.sort_by(|left, right| left.path.cmp(&right.path));
    let mut out = String::new();
    for graphic in graphics {
        out.push_str(&render_tutorial_inline_graphic(graphic, output_dir));
    }
    out
}

fn render_tutorial_gui_steps(chapter: &TutorialChapter, output_dir: &Path) -> String {
    let mut out = String::new();
    out.push_str("\n## Walkthrough: GUI, CLI and Inner Agent\n\n");
    if chapter.gui_steps.is_empty() {
        out.push_str("- No interactive steps are required for this chapter.\n");
        return out;
    }
    if !chapter.cli_steps.is_empty() {
        out.push_str("Each step pairs GUI instructions with related terminal commands or guidance and a review-only inner-agent prompt. Some steps require GUI interaction; a listing command only inspects results, it does not perform the design. CLI snippets assume an installed `gentle_cli` and use GENtle's default `.gentle_state.json` unless stated otherwise. From a source checkout, replace `gentle_cli` with `cargo run --bin gentle_cli --`. Add `--state PATH` or `--project PATH` for an explicit sandbox; a separate CLI process does not inherit the open GUI project's unsaved state.\n\nIn the **GUI Shell**, enter only the shared command inside `gentle_cli shell '...'`, without the executable prefix or outer quotes. Run UI-opening commands there to open windows: a headless CLI returns the UI intent but does not open a GUI. Other terminal commands are not automatically GUI Shell commands. Inner-agent examples request a proposal for review; they are not executed during tutorial generation.\n\n");
    }
    for (idx, step) in chapter.gui_steps.iter().enumerate() {
        let step = step.trim();
        let cli_step = tutorial_step_at(&chapter.cli_steps, idx);
        let expectation = tutorial_step_at(&chapter.step_expectations, idx);
        if cli_step.is_none() && expectation.is_none() {
            out.push_str(&format!("{}. ", idx + 1));
            out.push_str(step);
            out.push('\n');
            out.push_str(&render_tutorial_step_graphics(chapter, idx + 1, output_dir));
            continue;
        }
        out.push_str(&format!(
            "### Step {}: {}\n\n",
            idx + 1,
            tutorial_step_heading(chapter, idx, step)
        ));
        out.push_str("**GUI**\n\n");
        out.push_str(step);
        out.push_str("\n\n");
        if let Some(cli_step) = cli_step {
            out.push_str("**CLI (terminal)**\n\n");
            out.push_str("```bash\n");
            out.push_str(&tutorial_cli_for_reader(cli_step));
            out.push_str("\n```\n\n");
        }
        out.push_str("**Ask the inner agent**\n\n");
        out.push_str("> ");
        out.push_str(&tutorial_agent_step(chapter, idx, step));
        out.push_str("\n\n");
        if let Some(expectation) = expectation {
            out.push_str("**Expected**\n\n> ");
            out.push_str(expectation);
            out.push_str("\n\n");
        }
        if let Some(rationale) = tutorial_step_at(&chapter.step_rationales, idx) {
            out.push_str("**Why it matters**\n\n");
            out.push_str(rationale);
            out.push_str("\n\n");
        }
        out.push_str(&render_tutorial_step_graphics(chapter, idx + 1, output_dir));
    }
    out
}

fn render_tutorial_cartoon_checkpoints(chapter: &TutorialChapter) -> String {
    if chapter.cartoon_checkpoints.is_empty() {
        return String::new();
    }
    let mut out = String::new();
    out.push_str("\n## Cartoon Interface Checkpoints\n\n");
    out.push_str("Treat each cartoon as a projection of the named contract, not as decorative evidence. The checks below constrain interpretation without upgrading planning to experimental fact.\n\n");
    for checkpoint in &chapter.cartoon_checkpoints {
        out.push_str("### ");
        out.push_str(checkpoint.role.title());
        out.push_str(": `");
        out.push_str(checkpoint.id.trim());
        out.push_str("`\n\n");
        out.push_str("- Contract: `");
        out.push_str(checkpoint.contract.trim());
        out.push_str("`\n");
        out.push_str("- Learner check: ");
        out.push_str(checkpoint.learner_check.trim());
        out.push('\n');
        for establishes in &checkpoint.establishes {
            out.push_str("- Establishes: ");
            out.push_str(establishes.trim());
            out.push('\n');
        }
        for nonclaim in &checkpoint.nonclaims {
            out.push_str("- Does not establish: ");
            out.push_str(nonclaim.trim());
            out.push('\n');
        }
        out.push('\n');
    }
    out
}

fn render_tutorial_outer_agent_replay(chapter: &TutorialChapter, workflow_path: &str) -> String {
    let state_name = chapter.id.replace('_', "-");
    // Online chapters may need to populate multi-gigabyte reference caches.
    // Keep the wrapper alive longer than the inner genome-prepare timeout;
    // offline/core replays retain the tighter feedback loop.
    let timeout_secs = match chapter.tier {
        TutorialTier::Online => 7_200,
        TutorialTier::Core | TutorialTier::Advanced => 300,
    };
    let mut out = String::new();
    out.push_str("\n## Ask an Outer Agent (MCP or ClawBio/OpenClaw)\n\n");
    out.push_str("An outer agent does not inherit the unsaved GUI project. Give it this chapter's canonical workflow and an explicit disposable state path; ask it to retain the structured result, artifacts and reproducibility receipt instead of replacing them with prose.\n\n");
    out.push_str("> Use GENtle's `gentle-cloning` skill to replay `");
    out.push_str(workflow_path);
    out.push_str("` against a new disposable state. First report the exact workflow, inputs, state path, outputs and whether the selected route needs confirmation. Do not infer state from an open GUI. Return the structured result, produced artifacts and reproducibility receipt, and state any unmet prerequisite.\n\n");
    out.push_str("Equivalent direct structured request for the generic wrapper:\n\n");
    out.push_str("```json\n");
    out.push_str("{\n");
    out.push_str("  \"schema\": \"gentle.clawbio_skill_request.v1\",\n");
    out.push_str("  \"mode\": \"workflow\",\n");
    out.push_str("  \"state_path\": \"/tmp/gentle-");
    out.push_str(&state_name);
    out.push_str(".state.json\",\n");
    out.push_str("  \"workflow_path\": \"");
    out.push_str(workflow_path);
    out.push_str("\",\n");
    out.push_str(&format!("  \"timeout_secs\": {timeout_secs}\n"));
    out.push_str("}\n");
    out.push_str("```\n\n");
    out.push_str("Submitting a direct structured request is an explicit wrapper invocation. If natural language selects a narrower delegated skill and that route mutates state, selects biological material or writes artifacts, the caller must preserve that skill's proposal/approval boundary and approve only the exact bound digest. This tutorial generation step does not invoke an agent or grant approval.\n");
    out
}

fn tutorial_inline_artifact_steps(graphics: &[TutorialGraphic]) -> HashMap<String, usize> {
    let mut inline_steps = HashMap::new();
    for graphic in graphics {
        if let Some(relative) = tutorial_generated_graphic_artifact_relative(graphic) {
            inline_steps.insert(relative, graphic.illustrates_step);
        }
    }
    inline_steps
}

fn render_tutorial_produced_artifacts(
    retained_artifacts: &[String],
    output_dir: &Path,
    graphics: &[TutorialGraphic],
) -> String {
    if retained_artifacts.is_empty() {
        return String::new();
    }
    let mut out = String::new();
    out.push_str("\n## What This Chapter Produces\n\n");
    let mut ordered = retained_artifacts.to_vec();
    let inline_steps = tutorial_inline_artifact_steps(graphics);
    ordered.sort_by(|a, b| {
        retained_artifact_render_rank(a)
            .cmp(&retained_artifact_render_rank(b))
            .then_with(|| a.cmp(b))
    });
    for retained in &ordered {
        let artifact_path = output_dir.join(retained);
        let link_target = format!("../{}", retained);
        let file_name = retained_artifact_file_name(retained);
        let extension = retained_artifact_extension(retained);
        let inline_step = inline_steps.get(retained);
        if matches!(extension.as_str(), "svg" | "png") && artifact_path.is_file() {
            out.push_str("- [`");
            out.push_str(retained);
            out.push_str("`](");
            out.push_str(&link_target);
            out.push_str(")\n\n");
            if let Some(step) = inline_step {
                out.push_str("  - Embedded above near Step ");
                out.push_str(&step.to_string());
                out.push_str("; kept here as an audit link.\n\n");
            }
            if extension == "svg"
                && let Some(preview) = retained_svg_text_preview(&artifact_path)
            {
                out.push_str("> SVG text labels: ");
                out.push_str(&preview);
                out.push_str(". If this embedded preview omits text in the GUI, open the linked SVG or use these labels as the figure legend.\n\n");
            }
            if inline_step.is_some() {
                continue;
            }
            out.push_str("![");
            out.push_str(&file_name);
            out.push_str("](");
            out.push_str(&link_target);
            out.push_str(")\n\n");
            continue;
        }
        out.push_str("- [`");
        out.push_str(retained);
        out.push_str("`](");
        out.push_str(&link_target);
        out.push(')');
        if let Some(preview) = retained_artifact_preview(&artifact_path) {
            out.push_str(" - ");
            out.push_str(&preview);
        }
        out.push('\n');
    }
    out
}

fn render_tutorial_provenance_section(
    chapter: &TutorialChapter,
    loaded: &LoadedWorkflowExample,
    executed: bool,
    online_enabled: bool,
    tutorial_source_path: &str,
    workflow_path: &str,
    generated_artifact_dir: &str,
    review_entry: Option<&TutorialReviewEntry>,
) -> String {
    let mut out = String::new();
    out.push_str("\n## Tutorial Provenance\n\n");
    out.push_str("- Chapter id: `");
    out.push_str(&chapter.id);
    out.push_str("`\n");
    out.push_str("- Tier: `");
    out.push_str(chapter.tier.as_str());
    out.push_str("`\n");
    out.push_str("- Example id: `");
    out.push_str(&chapter.example_id);
    out.push_str("`\n");
    out.push_str("- Tutorial source JSON: `");
    out.push_str(tutorial_source_path);
    out.push_str("`\n");
    out.push_str("- Workflow file: `");
    out.push_str(workflow_path);
    out.push_str("`\n");
    out.push_str("- Generated artifact dir: `");
    out.push_str(generated_artifact_dir);
    out.push_str("`\n");
    out.push_str("- Example test_mode: `");
    out.push_str(loaded.example.test_mode.as_str());
    out.push_str("`\n");
    out.push_str("- Executed during generation: `");
    out.push_str(if executed { "yes" } else { "no" });
    out.push_str("`\n");
    out.push_str("- Automated status: `");
    out.push_str(&tutorial_automated_status(chapter, executed));
    out.push_str("`\n");
    out.push_str("- Review status: `");
    out.push_str(&tutorial_review_status(review_entry));
    out.push_str("`\n");
    out.push_str("- Codex reviewed at: `");
    out.push_str(
        review_entry
            .and_then(|entry| entry.codex_reviewed_at.as_deref())
            .unwrap_or("not recorded"),
    );
    out.push_str("`\n");
    out.push_str("- Human reviewed at: `");
    out.push_str(
        review_entry
            .and_then(|entry| entry.human_reviewed_at.as_deref())
            .unwrap_or("not recorded"),
    );
    out.push_str("`\n");
    if chapter.tier == TutorialTier::Online && !online_enabled {
        out.push_str(
            "- Execution note: set `GENTLE_TEST_ONLINE=1` before `tutorial-generate` to execute this chapter.\n",
        );
    }
    out.push_str("- Inspect the source JSON when you need full option-level detail.\n");
    out
}

fn render_tutorial_feedback_section(chapter: &TutorialChapter) -> String {
    let mut out = String::new();
    out.push_str("\n## Feedback\n\n");
    out.push_str("If this tutorial is confusing, execution-stale, biologically suspect, or missing a useful figure, please open the matching tutorial issue template and include the context below.\n\n");
    out.push_str("- Tutorial title: `");
    out.push_str(&chapter.title);
    out.push_str("`\n");
    out.push_str("- Tutorial/chapter id: `");
    out.push_str(&chapter.id);
    out.push_str("`\n");
    out.push_str("- Step reached:\n");
    out.push_str("- Expected vs. actual:\n");
    out.push_str("- Interface used: GUI / CLI / Agent Assistant / ClawBio\n\n");
    out.push_str("Paste the Tutorial feedback context here:\n\n");
    out.push_str("```text\n\n```\n");
    out
}

fn render_tutorial_chapter_markdown(
    chapter: &TutorialChapter,
    loaded: &LoadedWorkflowExample,
    executed: bool,
    retained_artifacts: &[String],
    output_dir: &Path,
    provenance_output_dir: &Path,
    tutorial_source_dir: &Path,
    online_enabled: bool,
    concept_by_id: &HashMap<String, TutorialConcept>,
    chapter_by_id: &HashMap<String, TutorialChapter>,
    review_entry: Option<&TutorialReviewEntry>,
    review_stale_reason: Option<&str>,
) -> Result<String, String> {
    let workflow_path = display_path(&loaded.path);
    let tutorial_source_path = tutorial_source_path_for_id_lossy(tutorial_source_dir, &chapter.id);
    let generated_artifact_dir = display_path(
        &provenance_output_dir
            .join("artifacts")
            .join(markdown_file_stem(&chapter.id)),
    );
    let mut out = String::new();
    out.push_str(&render_tutorial_front_matter(
        chapter,
        loaded,
        &workflow_path,
        executed,
        review_entry,
        review_stale_reason,
        &generated_artifact_dir,
    ));
    out.push_str("# ");
    out.push_str(&chapter.title);
    out.push_str("\n\n");
    if !chapter.summary.trim().is_empty() {
        out.push_str(chapter.summary.trim());
        out.push('\n');
    }
    if !chapter.narrative.trim().is_empty() {
        out.push('\n');
        out.push_str(chapter.narrative.trim());
        out.push('\n');
    }
    out.push_str(&render_tutorial_guided_walkthrough_see_also(chapter));
    out.push_str("\n## What You Will Accomplish\n\n");
    for objective in &chapter.learning_objectives {
        out.push_str("- ");
        out.push_str(objective.trim());
        out.push('\n');
    }
    out.push_str("\n## Before You Start\n");
    out.push_str(&render_tutorial_prerequisites(chapter, chapter_by_id)?);
    out.push_str(&render_tutorial_local_execution_note(chapter));
    out.push_str("\n**Useful when:**\n\n");
    for use_case in &chapter.use_cases {
        out.push_str("- ");
        out.push_str(use_case.trim());
        out.push('\n');
    }
    out.push_str(&render_tutorial_at_a_glance(chapter));
    out.push_str(&render_tutorial_cartoon_checkpoints(chapter));
    out.push_str(&render_tutorial_gui_steps(chapter, output_dir));
    if !tutorial_chapter_has_complete_cli_steps(chapter) {
        out.push_str("\n## Complete Workflow Replay\n\n");
        out.push_str("When an individual GUI gesture has no standalone shell command, replay the complete canonical workflow:\n\n");
        out.push_str("```bash\n");
        out.push_str("gentle_cli workflow @");
        out.push_str(&workflow_path);
        out.push('\n');
        out.push_str("gentle_cli shell 'workflow @");
        out.push_str(&workflow_path);
        out.push_str("'\n");
        out.push_str("```\n");
    }
    if chapter.outer_agent_replay.unwrap_or(true) {
        out.push_str(&render_tutorial_outer_agent_replay(chapter, &workflow_path));
    }
    out.push_str("\n## Interpretation and Reference\n");
    out.push_str(&render_tutorial_parameters_that_matter(chapter));
    out.push_str(&render_tutorial_concepts_compact(chapter, concept_by_id)?);
    if !chapter.follow_up_commands.is_empty() {
        out.push_str("\n## Follow-up Commands\n\n");
        out.push_str("```bash\n");
        for command in &chapter.follow_up_commands {
            out.push_str(&tutorial_cli_for_reader(command.trim()));
            out.push('\n');
        }
        out.push_str("```\n");
    }
    if !chapter.checkpoints.is_empty() {
        out.push_str("\n## Checkpoints\n\n");
        for checkpoint in &chapter.checkpoints {
            out.push_str("- ");
            out.push_str(checkpoint.trim());
            out.push('\n');
        }
    }
    out.push_str(&render_tutorial_produced_artifacts(
        retained_artifacts,
        output_dir,
        &chapter.graphics,
    ));
    out.push_str(&render_tutorial_provenance_section(
        chapter,
        loaded,
        executed,
        online_enabled,
        &tutorial_source_path,
        &workflow_path,
        &generated_artifact_dir,
        review_entry,
    ));
    out.push_str(&render_tutorial_feedback_section(chapter));
    Ok(out)
}

fn render_tutorial_index(
    manifest: &TutorialManifest,
    chapters: &[TutorialGenerationChapter],
    online_enabled: bool,
    sorted_chapters: &[TutorialChapter],
    occurrences_by_concept: &HashMap<String, Vec<usize>>,
) -> String {
    let mut out = String::new();
    out.push_str("# GENtle Tutorial (Generated)\n\n");
    if !manifest.description.trim().is_empty() {
        out.push_str(manifest.description.trim());
        out.push_str("\n\n");
    }
    out.push_str("This folder is generated from:\n");
    out.push_str("- `docs/tutorial/sources/catalog_meta.json`\n");
    out.push_str("- `docs/tutorial/sources/*.json`\n");
    out.push_str("- `docs/examples/workflows/*.json`\n\n");
    out.push_str("Generated runtime manifest:\n");
    out.push_str("- `docs/tutorial/manifest.json`\n\n");
    out.push_str("Regenerate with:\n\n");
    out.push_str("```bash\n");
    out.push_str("cargo run --bin gentle_examples_docs -- tutorial-generate\n");
    out.push_str("```\n\n");
    out.push_str("Validate committed generated output:\n\n");
    out.push_str("```bash\n");
    out.push_str("cargo run --bin gentle_examples_docs -- tutorial-check\n");
    out.push_str("```\n\n");
    out.push_str("Recommended progression:\n");
    out.push_str(
        "- Start chapters in the GUI to understand biological intent and visual context.\n",
    );
    out.push_str("- Then use the command equivalents for repeatable runs and automation.\n\n");
    out.push_str("These chapters are generated from executable workflow JSON. They are stable, regenerable, and machine-checked, but they are reference material - not first-time walkthroughs. If you are new to GENtle, start with the guided walkthroughs in [`../README.md`](../README.md).\n\n");
    out.push_str("Each chapter row includes a review badge from `../review_manifest.json`; `review unreviewed` means the workflow is machine-checked but still needs a readability/biology pass from Codex or a human reviewer.\n\n");
    out.push_str("Online execution was ");
    out.push_str(if online_enabled {
        "enabled"
    } else {
        "disabled"
    });
    out.push_str(" (`GENTLE_TEST_ONLINE=");
    out.push_str(if online_enabled { "1`" } else { "0`" });
    out.push_str(" during generation).\n\n");
    out.push_str("## Chapters\n\n");
    let mut ordered = chapters.to_vec();
    ordered.sort_by(|a, b| {
        a.group_order
            .unwrap_or(usize::MAX)
            .cmp(&b.group_order.unwrap_or(usize::MAX))
            .then_with(|| {
                a.group_position
                    .unwrap_or(usize::MAX)
                    .cmp(&b.group_position.unwrap_or(usize::MAX))
            })
            .then_with(|| a.order.cmp(&b.order))
            .then_with(|| a.id.cmp(&b.id))
    });
    let mut last_group: Option<String> = None;
    for chapter in &ordered {
        let group = chapter
            .group_label
            .as_deref()
            .filter(|value| !value.trim().is_empty())
            .unwrap_or("Ungrouped");
        if last_group.as_deref() != Some(group) {
            if last_group.is_some() {
                out.push('\n');
            }
            out.push_str("### ");
            out.push_str(group);
            out.push_str("\n\n");
            last_group = Some(group.to_string());
        }
        let chapter_file = chapter_markdown_filename_from_parts(
            chapter.order,
            &chapter.id,
            chapter.decimal_id.as_deref(),
        );
        out.push_str("- ");
        if let Some(decimal_id) = chapter.decimal_id.as_deref() {
            out.push('`');
            out.push_str(decimal_id);
            out.push_str("` ");
        } else {
            out.push_str(&chapter.order.to_string());
            out.push_str(". ");
        }
        out.push('[');
        out.push_str(&chapter.title);
        out.push_str("](./chapters/");
        out.push_str(&chapter_file);
        out.push_str(") - `");
        out.push_str(&chapter.tier);
        out.push_str("` - example `");
        out.push_str(&chapter.example_id);
        out.push_str("` - executed `");
        out.push_str(if chapter.executed { "yes" } else { "no" });
        out.push_str("` - ");
        out.push_str(&tutorial_review_badge_markdown(
            &chapter.review_status,
            chapter.review_stale,
            chapter.codex_reviewed_at.as_deref(),
            chapter.human_reviewed_at.as_deref(),
            chapter.human_reviewer.as_deref(),
            chapter.review_issue_template_path.as_deref(),
            "../../../",
        ));
        out.push('\n');
    }
    out.push_str("\n## Concepts and Where They Recur\n\n");
    for concept in &manifest.concepts {
        out.push_str("- **");
        out.push_str(concept.name.trim());
        out.push_str("** (`");
        out.push_str(concept.id.trim());
        out.push_str("`): ");
        if concept.description.trim().is_empty() {
            out.push_str("No description provided.");
        } else {
            out.push_str(concept.description.trim());
        }
        out.push('\n');
        if let Some(indices) = occurrences_by_concept.get(&concept.id) {
            out.push_str("  - Appears in: ");
            for (idx, chapter_index) in indices.iter().enumerate() {
                if idx > 0 {
                    out.push_str(", ");
                }
                if let Some(chapter) = sorted_chapters.get(*chapter_index) {
                    out.push('[');
                    out.push_str(&chapter_link_label(chapter));
                    out.push_str("](");
                    out.push_str(&chapter_link_target(chapter, true));
                    out.push(')');
                }
            }
            out.push_str(".\n");
        }
    }
    out.push_str("\n## Source Summary\n\n");
    out.push_str("- Tutorial schema: `");
    out.push_str(&manifest.schema);
    out.push_str("`\n");
    out.push_str("- Chapter count: `");
    out.push_str(&manifest.chapters.len().to_string());
    out.push_str("`\n");
    out.push_str("- Generation report: [`report.json`](./report.json)\n");
    out
}

fn collect_regular_files(root: &Path) -> Result<Vec<PathBuf>, String> {
    let mut files = vec![];
    if !root.exists() {
        return Ok(files);
    }
    let mut stack = vec![root.to_path_buf()];
    while let Some(dir) = stack.pop() {
        let mut entries = vec![];
        for entry in fs::read_dir(&dir)
            .map_err(|e| format!("Could not read '{}': {e}", display_path(&dir)))?
        {
            let entry = entry.map_err(|e| format!("Could not read directory entry: {e}"))?;
            entries.push(entry.path());
        }
        entries.sort();
        for path in entries {
            if path.is_dir() {
                stack.push(path);
            } else if path.is_file() {
                if path
                    .file_name()
                    .map(|name| name == ".DS_Store")
                    .unwrap_or(false)
                {
                    continue;
                }
                files.push(path);
            }
        }
    }
    files.sort();
    Ok(files)
}

fn digest_file(path: &Path) -> Result<String, String> {
    crate::digest_utils::sha256_file_hex(path)
        .map_err(|e| format!("Could not read '{}' for checksum: {e}", display_path(path)))
}

fn checksum_map(root: &Path, exclude_names: &[&str]) -> Result<BTreeMap<String, String>, String> {
    let mut checksums = BTreeMap::new();
    let files = collect_regular_files(root)?;
    for file in files {
        let rel = file
            .strip_prefix(root)
            .map_err(|e| format!("Could not compute relative path: {e}"))?;
        let rel_str = display_path(rel);
        let excluded = exclude_names
            .iter()
            .any(|name| rel.file_name().map(|v| v == *name).unwrap_or(false));
        if excluded {
            continue;
        }
        checksums.insert(rel_str, digest_file(&file)?);
    }
    Ok(checksums)
}

fn directory_bytes_map(root: &Path) -> Result<BTreeMap<String, Vec<u8>>, String> {
    let mut map = BTreeMap::new();
    for file in collect_regular_files(root)? {
        let rel = file
            .strip_prefix(root)
            .map_err(|e| format!("Could not compute relative path: {e}"))?;
        let rel_str = display_path(rel);
        let bytes = fs::read(&file)
            .map_err(|e| format!("Could not read '{}': {e}", display_path(&file)))?;
        map.insert(rel_str, bytes);
    }
    Ok(map)
}

fn is_tutorial_text_artifact(path: &str) -> bool {
    Path::new(path)
        .extension()
        .and_then(|extension| extension.to_str())
        .is_some_and(|extension| {
            ["csv", "json", "md", "svg", "txt"]
                .iter()
                .any(|candidate| extension.eq_ignore_ascii_case(candidate))
        })
}

fn normalize_crlf(bytes: &[u8]) -> Cow<'_, [u8]> {
    if !bytes.windows(2).any(|pair| pair == b"\r\n") {
        return Cow::Borrowed(bytes);
    }

    let mut normalized = Vec::with_capacity(bytes.len());
    let mut offset = 0;
    while offset < bytes.len() {
        if bytes.get(offset..offset + 2) == Some(b"\r\n") {
            normalized.push(b'\n');
            offset += 2;
        } else {
            normalized.push(bytes[offset]);
            offset += 1;
        }
    }
    Cow::Owned(normalized)
}

const HISTORICAL_PANEL_REPORTS: [&str; 3] = [
    "artifacts/patz1_transcript_assay_panels_cli/artifacts/patz1_endpoint_end_matrix.report.json",
    "artifacts/patz1_transcript_assay_panels_cli/artifacts/patz1_routine_common_region_screen.report.json",
    "artifacts/patz1_transcript_assay_panels_cli/artifacts/patz1_sybr_juc_panel.report.json",
];

fn tutorial_panel_comparison_value(bytes: &[u8], require_current_generator: bool) -> Option<Value> {
    static VERSION: std::sync::LazyLock<regex::Regex> = std::sync::LazyLock::new(|| {
        regex::Regex::new(
            r"\A(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)(-[0-9A-Za-z-]+(\.[0-9A-Za-z-]+)*)?(\+[0-9A-Za-z-]+(\.[0-9A-Za-z-]+)*)?\z",
        )
        .expect("literal generator version pattern")
    });
    let mut report: Value = serde_json::from_slice(bytes).ok()?;
    if report.get("schema")?.as_str()? != "gentle.transcript_assay_panel.v2" {
        return None;
    }
    let mut generator_identity = None;
    for field in ["selected_assays", "short_sybr_junction_assays"] {
        let assays = report.get_mut(field)?.as_array_mut()?;
        if field == "selected_assays" && assays.is_empty() {
            return None;
        }
        for assay in assays {
            let summary = assay.get_mut("primer_pair_summary")?;
            if summary.get("schema")?.as_str()? != "gentle.primer_pair_summary.v2" {
                return None;
            }
            let version = summary
                .pointer("/provenance/gentle_version")?
                .as_str()?
                .to_string();
            let revision = summary
                .get("selection_audit_generator_revision")?
                .as_str()?
                .to_string();
            let valid_revision = revision == version
                || revision
                    .strip_prefix(&format!("{version}+git."))
                    .is_some_and(|sha| {
                        (7..=40).contains(&sha.len())
                            && sha.bytes().all(|byte| byte.is_ascii_hexdigit())
                    });
            if !VERSION.is_match(&version) || !valid_revision {
                return None;
            }
            if require_current_generator
                && (version != env!("CARGO_PKG_VERSION")
                    || revision != crate::about::GENTLE_SOURCE_REVISION)
            {
                return None;
            }
            let identity = (version, revision);
            if generator_identity
                .as_ref()
                .is_some_and(|previous| previous != &identity)
            {
                return None;
            }
            generator_identity = Some(identity);
            // Comparison-only projection: never rewrite stored provenance or
            // ignore similarly named fields elsewhere in the report.
            *summary.get_mut("selection_audit_generator_revision")? = Value::Null;
            *summary.pointer_mut("/provenance/gentle_version")? = Value::Null;
        }
    }
    Some(report)
}

fn tutorial_panel_reports_equal(expected: &[u8], actual: &[u8]) -> bool {
    match (
        tutorial_panel_comparison_value(expected, false),
        tutorial_panel_comparison_value(actual, true),
    ) {
        (Some(expected), Some(actual)) => expected == actual,
        _ => false,
    }
}

fn tutorial_generation_ledger_equal(
    expected: &BTreeMap<String, Vec<u8>>,
    actual: &BTreeMap<String, Vec<u8>>,
) -> bool {
    let parse_ledger = |files: &BTreeMap<String, Vec<u8>>| -> Option<Value> {
        let ledger: Value = serde_json::from_slice(files.get("report.json")?).ok()?;
        (ledger.get("schema")?.as_str()? == TUTORIAL_GENERATION_REPORT_SCHEMA).then_some(ledger)
    };
    let (Some(mut expected_ledger), Some(mut actual_ledger)) =
        (parse_ledger(expected), parse_ledger(actual))
    else {
        return false;
    };
    for path in HISTORICAL_PANEL_REPORTS {
        if !expected.contains_key(path) && !actual.contains_key(path) {
            continue;
        }
        let (Some(expected_bytes), Some(actual_bytes)) = (expected.get(path), actual.get(path))
        else {
            return false;
        };
        if !tutorial_panel_reports_equal(expected_bytes, actual_bytes) {
            return false;
        }
        for (ledger, bytes) in [
            (&mut expected_ledger, expected_bytes),
            (&mut actual_ledger, actual_bytes),
        ] {
            let Some(checksum) = ledger
                .get_mut("file_checksums")
                .and_then(|map| map.get_mut(path))
            else {
                return false;
            };
            if checksum.as_str() != Some(crate::digest_utils::sha256_hex_bytes(bytes).as_str()) {
                return false;
            }
            // Only after validating both original byte digests and replay
            // compatibility may their different checksum values be projected.
            *checksum = Value::Null;
        }
    }
    expected_ledger == actual_ledger
}

fn tutorial_generated_bytes_equal(path: &str, expected: &[u8], actual: &[u8]) -> bool {
    if HISTORICAL_PANEL_REPORTS.contains(&path) {
        return tutorial_panel_reports_equal(expected, actual);
    }
    if !is_tutorial_text_artifact(path) {
        return expected == actual;
    }
    normalize_crlf(expected) == normalize_crlf(actual)
}

fn summarize_path_list(paths: Vec<String>) -> String {
    const MAX_PATHS: usize = 12;
    if paths.is_empty() {
        return "none".to_string();
    }
    let total = paths.len();
    let mut listed: Vec<String> = paths.into_iter().take(MAX_PATHS).collect();
    if total > MAX_PATHS {
        listed.push(format!("... and {} more", total - MAX_PATHS));
    }
    listed.join(", ")
}

fn tutorial_generated_file_count_mismatch_message(
    expected: &BTreeMap<String, Vec<u8>>,
    actual: &BTreeMap<String, Vec<u8>>,
) -> String {
    let generated_only: Vec<String> = actual
        .keys()
        .filter(|path| !expected.contains_key(*path))
        .cloned()
        .collect();
    let committed_only: Vec<String> = expected
        .keys()
        .filter(|path| !actual.contains_key(*path))
        .cloned()
        .collect();
    format!(
        "Tutorial generated file count mismatch: expected {}, got {}; generated-only files: {}; committed-only files: {}",
        expected.len(),
        actual.len(),
        summarize_path_list(generated_only),
        summarize_path_list(committed_only)
    )
}

fn tutorial_source_path_lookup_lossy(source_dir: &Path) -> HashMap<String, String> {
    let mut lookup = HashMap::new();
    let Ok(entries) = fs::read_dir(source_dir) else {
        return lookup;
    };
    for entry in entries.flatten() {
        let path = entry.path();
        if !path
            .extension()
            .and_then(|value| value.to_str())
            .map(|value| value.eq_ignore_ascii_case("json"))
            .unwrap_or(false)
        {
            continue;
        }
        let Ok(raw) = fs::read_to_string(&path) else {
            continue;
        };
        let Ok(unit) = serde_json::from_str::<TutorialSourceUnit>(&raw) else {
            continue;
        };
        lookup.insert(unit.id, display_path(&path));
    }
    lookup
}

fn tutorial_source_path_lookup(source_dir: &Path) -> HashMap<String, PathBuf> {
    let mut lookup = HashMap::new();
    let Ok(entries) = fs::read_dir(source_dir) else {
        return lookup;
    };
    for entry in entries.flatten() {
        let path = entry.path();
        if !path
            .extension()
            .and_then(|value| value.to_str())
            .map(|value| value.eq_ignore_ascii_case("json"))
            .unwrap_or(false)
        {
            continue;
        }
        let Ok(raw) = fs::read_to_string(&path) else {
            continue;
        };
        let Ok(unit) = serde_json::from_str::<TutorialSourceUnit>(&raw) else {
            continue;
        };
        lookup.insert(unit.id, path);
    }
    lookup
}

fn tutorial_source_path_for_id_lossy(source_dir: &Path, tutorial_id: &str) -> String {
    tutorial_source_path_lookup_lossy(source_dir)
        .remove(tutorial_id)
        .unwrap_or_else(|| display_path(&source_dir.join(format!("{tutorial_id}.json"))))
}

fn workflow_example_path_for_id_lossy(example_dir: &Path, example_id: &str) -> String {
    let mut lookup = HashMap::new();
    if let Ok(entries) = fs::read_dir(example_dir) {
        for entry in entries.flatten() {
            let path = entry.path();
            if !path
                .extension()
                .and_then(|value| value.to_str())
                .map(|value| value.eq_ignore_ascii_case("json"))
                .unwrap_or(false)
            {
                continue;
            }
            let Ok(raw) = fs::read_to_string(&path) else {
                continue;
            };
            let Ok(example) = serde_json::from_str::<WorkflowExample>(&raw) else {
                continue;
            };
            lookup.insert(example.id, display_path(&path));
        }
    }
    lookup
        .remove(example_id)
        .unwrap_or_else(|| display_path(&example_dir.join(format!("{example_id}.json"))))
}

fn resolve_tutorial_dependency_path(repo_root: &Path, path: impl AsRef<Path>) -> PathBuf {
    let path = path.as_ref();
    if path.is_absolute() {
        path.to_path_buf()
    } else {
        repo_root.join(path)
    }
}

fn is_generated_tutorial_catalog_path(path: &str) -> bool {
    path.trim()
        .replace('\\', "/")
        .starts_with("docs/tutorial/generated/")
}

fn tutorial_source_dependencies(
    tutorial_id: &str,
    source_path: Option<&PathBuf>,
    catalog_path: &str,
    example_id: Option<&str>,
    graphics: &[TutorialGraphic],
    repo_root: &Path,
) -> Vec<TutorialReviewDependency> {
    let mut dependencies = Vec::new();
    if let Some(path) = source_path {
        dependencies.push(TutorialReviewDependency {
            label: "source JSON".to_string(),
            path: path.clone(),
        });
    }
    if !catalog_path.trim().is_empty() && !is_generated_tutorial_catalog_path(catalog_path) {
        dependencies.push(TutorialReviewDependency {
            label: "tutorial Markdown".to_string(),
            path: resolve_tutorial_dependency_path(repo_root, catalog_path.trim()),
        });
    }
    if let Some(example_id) = example_id.map(str::trim).filter(|value| !value.is_empty()) {
        dependencies.push(TutorialReviewDependency {
            label: "workflow JSON".to_string(),
            path: resolve_tutorial_dependency_path(
                repo_root,
                Path::new(DEFAULT_WORKFLOW_EXAMPLE_DIR).join(format!("{example_id}.json")),
            ),
        });
    }
    for graphic in graphics {
        if graphic.path.trim().is_empty() {
            continue;
        }
        dependencies.push(TutorialReviewDependency {
            label: format!("declared graphic for tutorial '{}'", tutorial_id),
            path: resolve_tutorial_dependency_path(repo_root, graphic.path.trim()),
        });
    }
    dependencies
}

fn tutorial_review_dependency_stale_reason(
    entry: Option<&TutorialReviewEntry>,
    dependencies: &[TutorialReviewDependency],
) -> Result<Option<String>, String> {
    let Some(reviewed_at) = entry.and_then(|entry| entry.human_reviewed_at.as_deref()) else {
        return Ok(None);
    };
    let reviewed_at = reviewed_at.trim();
    if reviewed_at.is_empty() {
        return Ok(None);
    }
    let reviewed_date = parse_review_date(reviewed_at)?;
    let mut missing_graphics = dependencies
        .iter()
        .filter(|dependency| dependency.label.starts_with("declared graphic"))
        .filter(|dependency| !dependency.path.exists())
        .map(|dependency| {
            format!(
                "{} '{}' is missing after human review date {}",
                dependency.label,
                tutorial_review_dependency_path(&dependency.path),
                reviewed_at
            )
        })
        .collect::<Vec<_>>();
    missing_graphics.sort();
    if let Some(reason) = missing_graphics.into_iter().next() {
        return Ok(Some(reason));
    }
    let mut stale_dependencies = Vec::new();
    for dependency in dependencies {
        let modified = git_review_date(&dependency.path, true)?;
        if review_date_after(modified, reviewed_date) {
            stale_dependencies.push((
                modified,
                tutorial_review_dependency_priority(&dependency.label),
                format!(
                    "{} '{}' changed after human review date {}",
                    dependency.label,
                    tutorial_review_dependency_path(&dependency.path),
                    reviewed_at
                ),
            ));
        }
    }
    stale_dependencies.sort_by(|left, right| {
        right
            .0
            .cmp(&left.0)
            .then_with(|| left.1.cmp(&right.1))
            .then_with(|| left.2.cmp(&right.2))
    });
    Ok(stale_dependencies
        .into_iter()
        .next()
        .map(|(_, _, reason)| reason))
}

fn tutorial_review_dependency_priority(label: &str) -> usize {
    if label == "source JSON" {
        0
    } else if label == "workflow JSON" {
        1
    } else if label == "tutorial Markdown" {
        2
    } else if label.starts_with("declared graphic") {
        3
    } else {
        4
    }
}

fn tutorial_review_dependency_stale_reasons(
    manifest_path: &Path,
    manifest: &TutorialManifest,
    review_by_id: &HashMap<String, TutorialReviewEntry>,
) -> Result<HashMap<String, String>, String> {
    let source_dir = tutorial_source_dir_for_manifest(manifest_path);
    let source_path_by_id = tutorial_source_path_lookup(&source_dir);
    let repo_root = tutorial_repo_root_for_source_dir(&source_dir);
    let mut reasons = HashMap::new();
    if source_dir.exists() {
        for unit in load_tutorial_source_units(&source_dir)? {
            let Some(reason) = tutorial_review_dependency_stale_reason(
                review_by_id.get(&unit.id),
                &tutorial_source_dependencies(
                    &unit.id,
                    source_path_by_id.get(&unit.id),
                    unit.catalog
                        .as_ref()
                        .map(|catalog| catalog.path.as_str())
                        .unwrap_or_default(),
                    unit.generated_chapter
                        .as_ref()
                        .map(|chapter| chapter.example_id.as_str()),
                    &unit.graphics,
                    &repo_root,
                ),
            )?
            else {
                continue;
            };
            reasons.insert(unit.id, reason);
        }
    }
    for chapter in &manifest.chapters {
        if reasons.contains_key(&chapter.id) {
            continue;
        }
        let workflow_dependency = TutorialReviewDependency {
            label: "workflow JSON".to_string(),
            path: resolve_tutorial_dependency_path(
                &repo_root,
                Path::new(DEFAULT_WORKFLOW_EXAMPLE_DIR)
                    .join(format!("{}.json", chapter.example_id)),
            ),
        };
        if let Some(reason) = tutorial_review_dependency_stale_reason(
            review_by_id.get(&chapter.id),
            &[workflow_dependency],
        )? {
            reasons.insert(chapter.id.clone(), reason);
        }
    }
    Ok(reasons)
}

fn tutorial_source_dir_for_manifest(manifest_path: &Path) -> PathBuf {
    manifest_path
        .parent()
        .map(|parent| parent.join("sources"))
        .unwrap_or_else(|| PathBuf::from(DEFAULT_TUTORIAL_SOURCE_DIR))
}

fn tutorial_chapter_for_generated_path<'a>(
    manifest: &'a TutorialManifest,
    rel_path: &str,
) -> Option<&'a TutorialChapter> {
    let rel_path = rel_path.trim();
    for chapter in &manifest.chapters {
        let chapter_file = format!("chapters/{}", markdown_path_for_chapter(chapter));
        if rel_path == chapter_file {
            return Some(chapter);
        }
        let artifact_prefix = format!("artifacts/{}/", markdown_file_stem(&chapter.id));
        if rel_path.starts_with(&artifact_prefix) {
            return Some(chapter);
        }
    }
    None
}

fn tutorial_check_issue_template_for_path(rel_path: Option<&str>) -> &'static str {
    match rel_path {
        Some(path)
            if path.starts_with("artifacts/")
                && (path.ends_with(".svg")
                    || path.ends_with(".png")
                    || path.ends_with(".jpg")
                    || path.ends_with(".jpeg")) =>
        {
            "Tutorial artifact/figure problem"
        }
        Some(path) if path.starts_with("artifacts/") => "Tutorial artifact/figure problem",
        Some(path) if path.starts_with("chapters/") || path.ends_with(".md") => {
            "Tutorial confusion"
        }
        _ => "Tutorial execution failure",
    }
}

fn extract_tutorial_chapter_id_from_error(error: &str) -> Option<String> {
    let marker = "Tutorial chapter '";
    let start = error.find(marker)? + marker.len();
    let rest = &error[start..];
    let end = rest.find('\'')?;
    let id = rest[..end].trim();
    (!id.is_empty()).then(|| id.to_string())
}

fn tutorial_check_feedback_context(
    manifest: &TutorialManifest,
    examples: &[LoadedWorkflowExample],
    tutorial_source_dir: &Path,
    manifest_path: &Path,
    expected_output_dir: &Path,
    rel_path: Option<&str>,
    chapter_id_hint: Option<&str>,
    failing_check: &str,
) -> String {
    let source_paths = tutorial_source_path_lookup_lossy(tutorial_source_dir);
    let example_by_id = example_lookup(examples);
    let chapter = rel_path
        .and_then(|path| tutorial_chapter_for_generated_path(manifest, path))
        .or_else(|| {
            chapter_id_hint.and_then(|id| manifest.chapters.iter().find(|chapter| chapter.id == id))
        });
    let issue_template = tutorial_check_issue_template_for_path(rel_path);
    let mut out = String::new();
    out.push_str("\n\nTutorial feedback context\n");
    out.push_str("-------------------------\n");
    if let Some(chapter) = chapter {
        let workflow_path = example_by_id
            .get(&chapter.example_id)
            .map(|loaded| display_path(&loaded.path))
            .unwrap_or_else(|| "(workflow example not found)".to_string());
        let source_path = source_paths
            .get(&chapter.id)
            .cloned()
            .unwrap_or_else(|| "(tutorial source JSON not found)".to_string());
        out.push_str(&format!("Chapter: {} {}\n", chapter.order, chapter.title));
        out.push_str(&format!("Tutorial id: {}\n", chapter.id));
        out.push_str(&format!("Tier: {}\n", chapter.tier.as_str()));
        out.push_str(&format!("Source JSON: {source_path}\n"));
        out.push_str(&format!("Workflow: {workflow_path}\n"));
        out.push_str(&format!(
            "Generated chapter: {}\n",
            display_path(
                &expected_output_dir
                    .join("chapters")
                    .join(markdown_path_for_chapter(chapter))
            )
        ));
        out.push_str(&format!(
            "Artifact dir: {}\n",
            display_path(
                &expected_output_dir
                    .join("artifacts")
                    .join(markdown_file_stem(&chapter.id))
            )
        ));
    } else {
        out.push_str("Chapter: (not identified)\n");
        out.push_str(&format!("Manifest: {}\n", display_path(manifest_path)));
        out.push_str(&format!(
            "Tutorial source dir: {}\n",
            display_path(tutorial_source_dir)
        ));
        out.push_str(&format!(
            "Generated tutorial dir: {}\n",
            display_path(expected_output_dir)
        ));
    }
    if let Some(path) = rel_path {
        out.push_str(&format!("Affected generated path: {path}\n"));
    }
    out.push_str(&format!("Failing check: {failing_check}\n"));
    out.push_str(&format!("Suggested issue template: {issue_template}\n"));
    out.push_str("When reporting, include what you expected, what happened, and whether you used GUI, CLI, Agent Assistant, or ClawBio.\n");
    out
}

pub fn generate_tutorial_docs(
    source_dir: &Path,
    manifest_path: &Path,
    output_dir: &Path,
    repo_root: &Path,
) -> Result<TutorialGenerationReport, String> {
    let examples = load_workflow_examples(source_dir)?;
    let example_by_id = example_lookup(&examples);
    let manifest = load_tutorial_manifest(manifest_path)?;
    validate_tutorial_manifest_against_examples(&manifest, &examples)?;
    let review_context = tutorial_review_context(manifest_path, &manifest)?;
    let mut warnings = review_context.warnings.clone();
    let tutorial_source_dir = tutorial_source_dir_for_manifest(manifest_path);
    let provenance_output_dir = manifest_path
        .parent()
        .map(|parent| parent.join("generated"))
        .unwrap_or_else(|| PathBuf::from(DEFAULT_TUTORIAL_OUTPUT_DIR));
    let concept_by_id = tutorial_concept_lookup(&manifest.concepts)?;
    let sorted_chapters = sorted_manifest_chapters(&manifest);
    let chapter_by_id = tutorial_chapter_lookup(&sorted_chapters);
    let occurrences_by_concept = concept_occurrences(&sorted_chapters);
    if output_dir.exists() {
        fs::remove_dir_all(output_dir)
            .map_err(|e| format!("Could not clean '{}': {e}", display_path(output_dir)))?;
    }
    fs::create_dir_all(output_dir)
        .map_err(|e| format!("Could not create '{}': {e}", display_path(output_dir)))?;
    let chapters_dir = output_dir.join("chapters");
    fs::create_dir_all(&chapters_dir)
        .map_err(|e| format!("Could not create '{}': {e}", display_path(&chapters_dir)))?;
    let artifacts_dir = output_dir.join("artifacts");
    fs::create_dir_all(&artifacts_dir)
        .map_err(|e| format!("Could not create '{}': {e}", display_path(&artifacts_dir)))?;

    let online_enabled = online_example_tests_enabled();
    let mut chapter_reports: Vec<TutorialGenerationChapter> = vec![];

    for chapter in &sorted_chapters {
        let loaded = example_by_id
            .get(&chapter.example_id)
            .ok_or_else(|| {
                format!(
                    "Tutorial chapter '{}' references unknown example '{}'",
                    chapter.id, chapter.example_id
                )
            })?
            .clone();
        // Keep committed documentation independent of optional native tools.
        // Their real runtime check is separate in tutorial-check and the focused test.
        let mut executed = chapter.tier.should_execute(online_enabled)
            && loaded.example.test_mode != ExampleTestMode::OptionalBlast;
        if chapter.tier == TutorialTier::Online
            && !executed
            && chapter
                .local_execution_note
                .as_deref()
                .map(str::trim)
                .unwrap_or_default()
                .is_empty()
        {
            return Err(format!(
                "Tutorial chapter '{}' is online and skipped during generation; add `local_execution_note` so readers know how to run it locally",
                chapter.id
            ));
        }
        let run_dir =
            TempDir::new().map_err(|e| format!("Could not create temp run directory: {e}"))?;
        if executed {
            let execution_result = validate_example_required_files(&loaded.example, repo_root)
                .and_then(|_| {
                    run_example_workflow_in_dir(&loaded.example, repo_root, run_dir.path())
                });
            if let Err(error) = execution_result {
                if tutorial_review_entry_exempts_execution_failure(
                    review_context.entries_by_id.get(&chapter.id),
                ) {
                    warnings.push(format!(
                        "Tutorial '{}' is deprecated or replaced and did not block generation despite execution failure: {}",
                        chapter.id, error
                    ));
                    executed = false;
                } else {
                    return Err(error);
                }
            }
        }
        let mut retained_artifacts = vec![];
        if executed {
            let annotations = tutorial_annotation_paths(repo_root, &loaded.example.required_files);
            for retain_output in &chapter.retain_outputs {
                let retained = copy_retained_output(
                    chapter,
                    run_dir.path(),
                    output_dir,
                    retain_output,
                    &annotations,
                )?;
                retained_artifacts.push(retained);
            }
        }
        retained_artifacts.sort();
        let chapter_markdown = render_tutorial_chapter_markdown(
            chapter,
            &loaded,
            executed,
            &retained_artifacts,
            output_dir,
            &provenance_output_dir,
            &tutorial_source_dir,
            online_enabled,
            &concept_by_id,
            &chapter_by_id,
            review_context.entries_by_id.get(&chapter.id),
            review_context
                .stale_reasons_by_id
                .get(&chapter.id)
                .map(String::as_str),
        )?;
        let chapter_file = markdown_path_for_chapter(chapter);
        let chapter_out_path = chapters_dir.join(&chapter_file);
        fs::write(&chapter_out_path, chapter_markdown)
            .map_err(|e| format!("Could not write '{}': {e}", display_path(&chapter_out_path)))?;
        let review_projection = tutorial_review_projection(
            review_context.entries_by_id.get(&chapter.id),
            review_context.today,
            review_context.warn_after_months,
            review_context.stale_reasons_by_id.get(&chapter.id).cloned(),
        );
        chapter_reports.push(TutorialGenerationChapter {
            id: chapter.id.clone(),
            order: chapter.order,
            title: chapter.title.clone(),
            group: chapter.group.clone(),
            group_label: chapter.group_label.clone(),
            group_order: chapter.group_order,
            group_position: chapter.group_position,
            decimal_id: chapter.decimal_id.clone(),
            tier: chapter.tier.as_str().to_string(),
            example_id: chapter.example_id.clone(),
            example_source: display_path(&loaded.path),
            concepts: chapter.concepts.clone(),
            executed,
            review_status: review_projection.status,
            codex_reviewed_at: review_projection.codex_reviewed_at,
            human_reviewed_at: review_projection.human_reviewed_at,
            human_reviewer: review_projection.human_reviewer,
            review_stale: review_projection.stale,
            review_stale_reason: review_projection.stale_reason,
            review_issue_template: review_projection.issue_template,
            review_issue_template_path: review_projection.issue_template_path,
            graphics: chapter.graphics.clone(),
            retained_artifacts,
        });
    }

    let readme = render_tutorial_index(
        &manifest,
        &chapter_reports,
        online_enabled,
        &sorted_chapters,
        &occurrences_by_concept,
    );
    let readme_path = output_dir.join("README.md");
    fs::write(&readme_path, readme)
        .map_err(|e| format!("Could not write '{}': {e}", display_path(&readme_path)))?;

    let file_checksums = checksum_map(output_dir, &["report.json"])?;
    let mut generated_files: Vec<String> = file_checksums.keys().cloned().collect();
    generated_files.push("report.json".to_string());
    generated_files.sort();
    let report = TutorialGenerationReport {
        schema: TUTORIAL_GENERATION_REPORT_SCHEMA.to_string(),
        manifest: display_path(manifest_path),
        source_examples: display_path(source_dir),
        chapter_count: chapter_reports.len(),
        online_enabled,
        generated_files,
        file_checksums,
        warnings,
        chapters: chapter_reports,
        agent_parity: None,
    };
    let report_path = output_dir.join("report.json");
    let report_json = serde_json::to_string_pretty(&report)
        .map_err(|e| format!("Could not serialize tutorial report: {e}"))?;
    fs::write(&report_path, report_json)
        .map_err(|e| format!("Could not write '{}': {e}", display_path(&report_path)))?;
    Ok(report)
}

pub fn check_tutorial_generated(
    source_dir: &Path,
    manifest_path: &Path,
    expected_output_dir: &Path,
    repo_root: &Path,
) -> Result<TutorialGenerationReport, String> {
    let tutorial_source_dir = tutorial_source_dir_for_manifest(manifest_path);
    let parity_source_dir = repo_root.join(&tutorial_source_dir);
    // Custom legacy manifests need not have tutorial sources. When present,
    // validate all declared contracts before any workflow replay or writes.
    let parity = if parity_source_dir.exists() {
        check_tutorial_agent_parity(&load_tutorial_source_units(&parity_source_dir)?, repo_root)
    } else {
        TutorialAgentParityCheck::default()
    };
    if let Some(error) = parity.failure_message() {
        return Err(error);
    }
    let examples = load_workflow_examples(source_dir)?;
    let manifest = load_tutorial_manifest(manifest_path)?;
    if !expected_output_dir.exists() {
        return Err(format!(
            "Expected generated tutorial directory '{}' does not exist. Run `tutorial-generate` first.",
            display_path(expected_output_dir)
        ));
    }
    let temp = TempDir::new().map_err(|e| format!("Could not create temp directory: {e}"))?;
    let generated_dir = temp.path().join("generated");
    let mut report = generate_tutorial_docs(source_dir, manifest_path, &generated_dir, repo_root)
        .map_err(|error| {
        let chapter_hint = extract_tutorial_chapter_id_from_error(&error);
        format!(
            "{}{}",
            error,
            tutorial_check_feedback_context(
                &manifest,
                &examples,
                &tutorial_source_dir,
                manifest_path,
                expected_output_dir,
                None,
                chapter_hint.as_deref(),
                "tutorial generation failed"
            )
        )
    })?;
    let expected = directory_bytes_map(expected_output_dir)?;
    let actual = directory_bytes_map(&generated_dir)?;
    if expected.len() != actual.len() {
        let affected_path = actual
            .keys()
            .find(|path| !expected.contains_key(*path))
            .or_else(|| expected.keys().find(|path| !actual.contains_key(*path)))
            .map(String::as_str);
        return Err(format!(
            "{}{}",
            tutorial_generated_file_count_mismatch_message(&expected, &actual),
            tutorial_check_feedback_context(
                &manifest,
                &examples,
                &tutorial_source_dir,
                manifest_path,
                expected_output_dir,
                affected_path,
                None,
                "generated tutorial file set differs from committed output"
            )
        ));
    }
    for (path, expected_bytes) in &expected {
        let actual_bytes = actual.get(path).ok_or_else(|| {
            format!(
                "{}{}",
                format!(
                    "Tutorial generated output is missing file '{}' in check run",
                    path
                ),
                tutorial_check_feedback_context(
                    &manifest,
                    &examples,
                    &tutorial_source_dir,
                    manifest_path,
                    expected_output_dir,
                    Some(path),
                    None,
                    "generated tutorial output is missing a committed file"
                )
            )
        })?;
        let equivalent = if path == "report.json" {
            tutorial_generation_ledger_equal(&expected, &actual)
        } else {
            tutorial_generated_bytes_equal(path, expected_bytes, actual_bytes)
        };
        if !equivalent {
            return Err(format!(
                "{}{}",
                format!(
                    "Tutorial generated file '{}' differs from committed version",
                    path
                ),
                tutorial_check_feedback_context(
                    &manifest,
                    &examples,
                    &tutorial_source_dir,
                    manifest_path,
                    expected_output_dir,
                    Some(path),
                    None,
                    "generated tutorial file differs from committed version"
                )
            ));
        }
    }
    for path in actual.keys() {
        if !expected.contains_key(path) {
            return Err(format!(
                "{}{}",
                format!(
                    "Tutorial generated output contains unexpected file '{}'",
                    path
                ),
                tutorial_check_feedback_context(
                    &manifest,
                    &examples,
                    &tutorial_source_dir,
                    manifest_path,
                    expected_output_dir,
                    Some(path),
                    None,
                    "generated tutorial output contains an unexpected file"
                )
            ));
        }
    }
    for chapter in &manifest.chapters {
        let Some(loaded) = examples
            .iter()
            .find(|loaded| loaded.example.id == chapter.example_id)
        else {
            continue;
        };
        if loaded.example.test_mode == ExampleTestMode::OptionalBlast
            && chapter.tier.should_execute(report.online_enabled)
        {
            validate_example_required_files(&loaded.example, repo_root)?;
            let skipped = check_optional_blast_runtime_with(probe_blast_tool, || {
                let run_dir =
                    TempDir::new().map_err(|e| format!("Could not create temp directory: {e}"))?;
                run_example_workflow_in_dir(&loaded.example, repo_root, run_dir.path())
            })
            .map_err(|error| format!("Tutorial '{}': {error}", chapter.id))?;
            if let Some(reason) = skipped {
                report
                    .warnings
                    .push(format!("Tutorial '{}': {reason}", chapter.id));
            }
        }
    }
    report.agent_parity = Some(parity.summary);
    Ok(report)
}

fn test_mode_doc(test_mode: ExampleTestMode) -> &'static str {
    match test_mode {
        ExampleTestMode::Always => "always (included in default test runs)",
        ExampleTestMode::Skip => "skip (validated for syntax only)",
        ExampleTestMode::OptionalBlast => {
            "optional_blast (runtime checked only when BLAST+ tools are installed)"
        }
        ExampleTestMode::Online => {
            "online (run only when GENTLE_TEST_ONLINE=1 with working internet)"
        }
    }
}

pub fn render_example_markdown(loaded: &LoadedWorkflowExample) -> Result<String, String> {
    let workflow_json = serde_json::to_string_pretty(&loaded.example.workflow).map_err(|e| {
        format!(
            "Could not serialize workflow example '{}': {e}",
            loaded.example.id
        )
    })?;
    let source_path = display_path(&loaded.path);
    let mut out = String::new();
    out.push_str("# ");
    out.push_str(&loaded.example.title);
    out.push('\n');
    out.push('\n');
    out.push_str("- Example id: `");
    out.push_str(&loaded.example.id);
    out.push_str("`\n");
    out.push_str("- Source file: `");
    out.push_str(&source_path);
    out.push_str("`\n");
    out.push_str("- Test mode: `");
    out.push_str(loaded.example.test_mode.as_str());
    out.push_str("` (");
    out.push_str(test_mode_doc(loaded.example.test_mode));
    out.push_str(")\n");
    if !loaded.example.required_files.is_empty() {
        out.push_str("- Required files:\n");
        for required in &loaded.example.required_files {
            out.push_str("  - `");
            out.push_str(required);
            out.push_str("`\n");
        }
    }
    if !loaded.example.summary.trim().is_empty() {
        out.push('\n');
        out.push_str(&loaded.example.summary);
        out.push('\n');
    }
    out.push('\n');
    out.push_str("## Canonical Workflow JSON\n\n");
    out.push_str("```json\n");
    out.push_str(&workflow_json);
    out.push_str("\n```\n\n");
    out.push_str("## CLI\n\n");
    out.push_str("```bash\n");
    out.push_str("cargo run --bin gentle_cli -- workflow @");
    out.push_str(&source_path);
    out.push_str("\n```\n\n");
    out.push_str("## Shared Shell\n\n");
    out.push_str("```bash\n");
    out.push_str("cargo run --bin gentle_cli -- shell 'workflow @");
    out.push_str(&source_path);
    out.push_str("'\n```\n\n");
    out.push_str("## JavaScript Shell\n\n");
    out.push_str("```javascript\n");
    out.push_str("const state = { sequences: {}, metadata: {}, display: {}, lineage: {} };\n");
    out.push_str("const workflow = ");
    out.push_str(&workflow_json);
    out.push_str(";\n");
    out.push_str("const run = apply_workflow(state, workflow);\n");
    out.push_str("console.log(run.results.map(r => r.op_id));\n");
    out.push_str("```\n\n");
    out.push_str("## Lua Shell\n\n");
    out.push_str("```lua\n");
    out.push_str("local project = { sequences = {}, metadata = {}, display = {}, lineage = {} }\n");
    out.push_str("local workflow_json = [[\n");
    out.push_str(&workflow_json);
    out.push_str("\n]]\n");
    out.push_str("local run = apply_workflow(project, workflow_json)\n");
    out.push_str("for i, result in ipairs(run.results) do print(i, result.op_id) end\n");
    out.push_str("```\n");
    Ok(out)
}

pub fn render_examples_index(examples: &[LoadedWorkflowExample]) -> String {
    let mut out = String::new();
    out.push_str("# GENtle Protocol-First Workflow Examples\n\n");
    out.push_str("This folder is generated from canonical workflow examples in ");
    out.push_str("`docs/examples/workflows`.\n\n");
    out.push_str("Regenerate with:\n\n");
    out.push_str("```bash\n");
    out.push_str("cargo run --bin gentle_examples_docs -- generate\n");
    out.push_str("```\n\n");
    out.push_str("Validation-only mode:\n\n");
    out.push_str("```bash\n");
    out.push_str("cargo run --bin gentle_examples_docs -- --check\n");
    out.push_str("```\n\n");
    out.push_str("Online test opt-in:\n\n");
    out.push_str("```bash\n");
    out.push_str("GENTLE_TEST_ONLINE=1 cargo test workflow_examples -- --test-threads=1\n");
    out.push_str("```\n\n");
    out.push_str("## Examples\n\n");
    for loaded in examples {
        let stem = markdown_file_stem(&loaded.example.id);
        out.push_str("- [");
        out.push_str(&loaded.example.id);
        out.push_str("](./");
        out.push_str(&stem);
        out.push_str(".md)");
        out.push_str(" - ");
        out.push_str(loaded.example.test_mode.as_str());
        if !loaded.example.summary.trim().is_empty() {
            out.push_str(" - ");
            out.push_str(loaded.example.summary.trim());
        }
        out.push('\n');
    }
    out
}

pub fn generate_workflow_example_docs(
    source_dir: &Path,
    output_dir: &Path,
) -> Result<WorkflowExampleDocReport, String> {
    let examples = load_workflow_examples(source_dir)?;
    fs::create_dir_all(output_dir)
        .map_err(|e| format!("Could not create '{}': {e}", display_path(output_dir)))?;
    let mut generated_files = vec![];
    for loaded in &examples {
        let stem = markdown_file_stem(&loaded.example.id);
        let output_path = output_dir.join(format!("{stem}.md"));
        let markdown = render_example_markdown(loaded)?;
        fs::write(&output_path, markdown)
            .map_err(|e| format!("Could not write '{}': {e}", display_path(&output_path)))?;
        generated_files.push(display_path(&output_path));
    }
    let index_path = output_dir.join("README.md");
    fs::write(&index_path, render_examples_index(&examples))
        .map_err(|e| format!("Could not write '{}': {e}", display_path(&index_path)))?;
    generated_files.push(display_path(&index_path));
    Ok(WorkflowExampleDocReport {
        source_dir: display_path(source_dir),
        output_dir: display_path(output_dir),
        example_count: examples.len(),
        generated_files,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn screenshot_svg_caption_does_not_mislabel_annotation_numbers_as_figure_text() {
        let dir = TempDir::new().expect("temp screenshot dir");
        let path = dir.path().join("context.svg");
        fs::write(
            &path,
            r#"<svg xmlns="http://www.w3.org/2000/svg"><text>1</text></svg>"#,
        )
        .expect("write screenshot projection");
        let graphic = TutorialGraphic {
            kind: "screenshot".to_string(),
            path: path.to_string_lossy().into_owned(),
            caption: "Interaction context".to_string(),
            illustrates_step: 1,
            capture_date: Some("2026-09-08".to_string()),
            regen_command: None,
        };

        let rendered = render_tutorial_inline_graphic(&graphic, dir.path());

        assert!(rendered.contains("Interaction context"));
        assert!(!rendered.contains("SVG text labels:"));
    }
    use crate::engine::{
        GeneTranscriptAssayRoutineRequest, SequenceFeatureQualifierFilter, SequenceFeatureQuery,
        TranscriptAssayKind, TranscriptAssayPanelCompletionStatus, TranscriptAssayPanelReport,
    };
    use std::sync::Mutex;
    use std::{collections::BTreeSet, path::Path};

    static TEST_ENV_LOCK: Mutex<()> = Mutex::new(());

    struct EnvVarGuard {
        key: &'static str,
        previous: Option<String>,
    }

    impl EnvVarGuard {
        fn set(key: &'static str, value: &str) -> Self {
            let previous = std::env::var(key).ok();
            // SAFETY: Test-only mutation is serialized by TEST_ENV_LOCK.
            unsafe { std::env::set_var(key, value) };
            Self { key, previous }
        }
    }

    impl Drop for EnvVarGuard {
        fn drop(&mut self) {
            if let Some(value) = &self.previous {
                // SAFETY: Test-only mutation is serialized by TEST_ENV_LOCK.
                unsafe { std::env::set_var(self.key, value) };
            } else {
                // SAFETY: Test-only mutation is serialized by TEST_ENV_LOCK.
                unsafe { std::env::remove_var(self.key) };
            }
        }
    }

    fn example_dir() -> PathBuf {
        PathBuf::from(DEFAULT_WORKFLOW_EXAMPLE_DIR)
    }

    fn tutorial_manifest_path() -> PathBuf {
        PathBuf::from(DEFAULT_TUTORIAL_MANIFEST_PATH)
    }

    fn tutorial_catalog_path() -> PathBuf {
        PathBuf::from(DEFAULT_TUTORIAL_CATALOG_PATH)
    }

    fn tutorial_catalog_meta_path() -> PathBuf {
        PathBuf::from(DEFAULT_TUTORIAL_CATALOG_META_PATH)
    }

    fn tutorial_source_dir() -> PathBuf {
        PathBuf::from(DEFAULT_TUTORIAL_SOURCE_DIR)
    }

    fn tutorial_output_dir() -> PathBuf {
        PathBuf::from(DEFAULT_TUTORIAL_OUTPUT_DIR)
    }

    fn commit_synthetic_review_history(root: &Path, date: &str) {
        for args in [
            vec!["init", "--quiet"],
            vec!["add", "--all"],
            vec!["commit", "--quiet", "-m", "Synthetic review dependencies"],
        ] {
            let output = Command::new("git")
                .arg("-C")
                .arg(root)
                .args([
                    "-c",
                    "core.autocrlf=false",
                    "-c",
                    "commit.gpgsign=false",
                    "-c",
                    "user.name=Synthetic test",
                    "-c",
                    "user.email=fixture@example.invalid",
                    "-c",
                    "core.hooksPath=.disabled-hooks",
                ])
                .args(args)
                .env("GIT_AUTHOR_DATE", date)
                .env("GIT_COMMITTER_DATE", date)
                .output()
                .expect("run synthetic Git fixture command");
            assert!(
                output.status.success(),
                "{}",
                String::from_utf8_lossy(&output.stderr)
            );
        }
    }

    fn synthetic_review_entry() -> TutorialReviewEntry {
        TutorialReviewEntry {
            tutorial_id: "synthetic_review".into(),
            tutorial_kind: "guided_walkthrough".into(),
            tutorial_status: "active".into(),
            replaced_by: None,
            codex_reviewed_at: None,
            human_reviewed_at: Some("2024-01-01".into()),
            human_reviewer: Some("synthetic".into()),
        }
    }

    #[test]
    fn tutorial_review_history_ignores_checkout_mtimes_and_absolute_path_spelling() {
        let dir = TempDir::new().unwrap();
        let root = dir.path();
        let source = root.join("source.json");
        let graphic = root.join("graphic.png");
        fs::write(&source, b"{}\n").unwrap();
        fs::write(&graphic, b"synthetic image bytes").unwrap();
        commit_synthetic_review_history(root, "2024-01-02T00:00:00Z");
        fs::File::options()
            .write(true)
            .open(&graphic)
            .unwrap()
            .set_times(
                fs::FileTimes::new()
                    .set_modified(UNIX_EPOCH + std::time::Duration::from_secs(4_102_444_800)),
            )
            .unwrap();
        let dependencies = [
            TutorialReviewDependency {
                label: "declared graphic".into(),
                path: graphic.clone(),
            },
            TutorialReviewDependency {
                label: "source JSON".into(),
                path: source.clone(),
            },
        ];
        let entry = synthetic_review_entry();
        assert_eq!(git_review_date(&source, true).unwrap(), (2024, 1, 2));
        assert_eq!(git_review_date(&graphic, true).unwrap(), (2024, 1, 2));
        assert_eq!(git_review_date(&source, false).unwrap(), (2024, 1, 2));
        assert_eq!(
            tutorial_review_dependency_stale_reason(Some(&entry), &dependencies).unwrap(),
            Some("source JSON 'source.json' changed after human review date 2024-01-01".into())
        );
        fs::write(&graphic, b"new synthetic image bytes").unwrap();
        commit_synthetic_review_history(root, "2024-01-03T00:00:00Z");
        assert!(
            tutorial_review_dependency_stale_reason(Some(&entry), &dependencies)
                .unwrap()
                .unwrap()
                .starts_with("declared graphic 'graphic.png'")
        );
        fs::remove_file(&graphic).unwrap();
        assert_eq!(
            tutorial_review_dependency_stale_reason(Some(&entry), &dependencies).unwrap(),
            Some(
                "declared graphic 'graphic.png' is missing after human review date 2024-01-01"
                    .into()
            )
        );
    }

    #[test]
    fn tutorial_review_history_unavailable_never_uses_checkout_time() {
        let dir = TempDir::new().unwrap();
        let path = dir.path().join("source.json");
        fs::write(&path, b"{}\n").unwrap();
        let entry = synthetic_review_entry();
        let dependencies = [TutorialReviewDependency {
            label: "source JSON".into(),
            path: path.clone(),
        }];
        // No repository, then an empty path history, then a failed Git lookup.
        for phase in 0..3 {
            if phase == 1 {
                fs::write(dir.path().join("tracked.txt"), b"synthetic\n").unwrap();
                fs::rename(&path, dir.path().join("pending.json")).unwrap();
                commit_synthetic_review_history(dir.path(), "2024-01-02T00:00:00Z");
                fs::rename(dir.path().join("pending.json"), &path).unwrap();
            } else if phase == 2 {
                fs::rename(dir.path().join(".git"), dir.path().join("saved-git")).unwrap();
                fs::write(dir.path().join(".git"), b"gitdir: missing-git-directory\n").unwrap();
            }
            let error =
                tutorial_review_dependency_stale_reason(Some(&entry), &dependencies).unwrap_err();
            assert!(
                error.contains("Tutorial review history unavailable"),
                "{error}"
            );
            assert!(
                error.contains("checkout mtimes are not evidence"),
                "{error}"
            );
        }
    }

    fn tutorial_blast_tools() -> Vec<crate::tool_overrides::ScopedToolOverrideGuard> {
        // These tutorials build real local indexes. Concurrent unit-test stubs
        // must not replace makeblastdb, blastdbcmd, or blastn midway through a run.
        [
            (
                crate::genomes::MAKEBLASTDB_ENV_BIN,
                crate::genomes::DEFAULT_MAKEBLASTDB_BIN,
            ),
            (
                crate::genomes::BLASTDBCMD_ENV_BIN,
                crate::genomes::DEFAULT_BLASTDBCMD_BIN,
            ),
            (
                crate::genomes::BLASTN_ENV_BIN,
                crate::genomes::DEFAULT_BLASTN_BIN,
            ),
        ]
        .into_iter()
        .map(|(key, executable)| {
            crate::tool_overrides::ScopedToolOverrideGuard::set(key, executable)
        })
        .collect()
    }

    fn minimal_tutorial_chapter(id: &str) -> TutorialChapter {
        TutorialChapter {
            id: id.to_string(),
            order: 1,
            title: "Minimal Tutorial".to_string(),
            group: None,
            group_label: None,
            group_order: None,
            group_position: None,
            decimal_id: None,
            example_id: "minimal_example".to_string(),
            tier: TutorialTier::Core,
            guide_path: None,
            summary: "Synthetic tutorial chapter.".to_string(),
            narrative: "Synthetic tutorial narrative.".to_string(),
            use_cases: vec!["Exercise tutorial review metadata.".to_string()],
            gui_steps: vec!["Open the tutorial.".to_string()],
            step_titles: vec![],
            cli_steps: vec![],
            agent_steps: vec![],
            outer_agent_replay: None,
            step_expectations: vec![],
            step_rationales: vec![],
            prerequisites: vec![],
            local_execution_note: None,
            learning_objectives: vec!["Understand tutorial review metadata.".to_string()],
            concepts: vec!["concept".to_string()],
            parameter_notes: vec![],
            follow_up_commands: vec![],
            retain_outputs: vec![],
            checkpoints: vec![],
            graphics: vec![],
            cartoon_checkpoints: vec![],
            gui_acceptance: None,
        }
    }

    fn lock_jaspar_registry_for_test() -> std::sync::MutexGuard<'static, ()> {
        crate::tf_motifs::test_registry_lock()
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }

    fn first_qualifier(feature: &gb_io::seq::Feature, key: &str) -> Option<String> {
        feature.qualifier_values(key).next().map(str::to_string)
    }

    fn markdown_image_targets(markdown: &str) -> Vec<String> {
        let mut targets = Vec::new();
        for line in markdown.lines() {
            let mut remaining = line;
            loop {
                let Some(image_start) = remaining.find("![") else {
                    break;
                };
                remaining = &remaining[image_start + 2..];
                let Some(target_start) = remaining.find("](") else {
                    break;
                };
                let after_target_start = &remaining[target_start + 2..];
                let Some(target_end) = after_target_start.find(')') else {
                    break;
                };
                let target = after_target_start[..target_end].trim();
                if !target.is_empty() {
                    let path_only = target.split_whitespace().next().unwrap_or(target).trim();
                    if !path_only.is_empty() {
                        targets.push(path_only.to_string());
                    }
                }
                remaining = &after_target_start[target_end + 1..];
            }
        }
        targets
    }

    #[test]
    fn workflow_examples_parse_and_render() {
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        assert!(
            !examples.is_empty(),
            "Expected at least one workflow example"
        );
        let markdown = render_example_markdown(&examples[0]).expect("render markdown");
        assert!(markdown.contains("Canonical Workflow JSON"));
        assert!(markdown.contains("cargo run --bin gentle_cli -- workflow @"));
    }

    #[test]
    fn workflow_examples_always_mode_executes() {
        let _serial = lock_jaspar_registry_for_test();
        crate::tf_motifs::reload();
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let repo_root = Path::new(".");
        let mut always_count = 0usize;
        for loaded in &examples {
            validate_example_required_files(&loaded.example, repo_root)
                .expect("required files must be present");
            if loaded.example.test_mode == ExampleTestMode::Always {
                always_count += 1;
                run_example_workflow(&loaded.example).expect("always example should execute");
            }
        }
        assert!(always_count > 0, "Expected at least one always example");
    }

    #[test]
    fn optional_blast_tutorial_cannot_retain_runtime_outputs() {
        let mut manifest = load_tutorial_manifest(&tutorial_manifest_path()).unwrap();
        let examples = load_workflow_examples(&example_dir()).unwrap();
        let chapter = manifest
            .chapters
            .iter_mut()
            .find(|chapter| chapter.id == "region_homology_promoter_modules_offline")
            .unwrap();
        chapter
            .retain_outputs
            .push("artifacts/homology.json".to_string());
        let error = validate_tutorial_manifest_against_examples(&manifest, &examples).unwrap_err();
        assert!(
            error.contains("optional_blast and cannot retain runtime outputs"),
            "{error}"
        );
    }

    #[test]
    fn optional_blast_runtime_skips_only_missing_tools() {
        for absent_index in 0..3 {
            let mut index = 0;
            let mut ran = false;
            let skipped = check_optional_blast_runtime_with(
                |_| {
                    let absent = index == absent_index;
                    index += 1;
                    if absent {
                        Err(std::io::Error::from(std::io::ErrorKind::NotFound))
                    } else {
                        Ok(true)
                    }
                },
                || {
                    ran = true;
                    Ok(())
                },
            )
            .expect("missing tools are optional");
            assert!(!ran);
            assert!(skipped.unwrap().contains("no BLAST acceptance is claimed"));
            assert_eq!(index, 3);
        }
    }

    #[test]
    fn optional_blast_runtime_runs_and_propagates_installed_tool_failures() {
        let mut ran = false;
        assert_eq!(
            check_optional_blast_runtime_with(
                |_| Ok(true),
                || {
                    ran = true;
                    Ok(())
                }
            )
            .unwrap(),
            None
        );
        assert!(ran);
        let broken = check_optional_blast_runtime_with(
            |_| Ok(false),
            || panic!("do not run with a broken tool"),
        )
        .unwrap_err();
        assert!(broken.contains("failed its version check"));
        let denied = check_optional_blast_runtime_with(
            |_| Err(std::io::Error::from(std::io::ErrorKind::PermissionDenied)),
            || panic!("permission errors are not absence"),
        )
        .unwrap_err();
        assert!(denied.contains("Could not run BLAST+ tool"));
        assert_eq!(
            check_optional_blast_runtime_with(
                |_| Ok(true),
                || { Err("invalid database".to_string()) }
            )
            .unwrap_err(),
            "invalid database"
        );
    }

    #[test]
    fn tp73_blast_fixture_matches_declared_coding_sequences() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR"));
        let fixture = root.join("test_files/fixtures/blast_tp73_isoforms");
        let manifest: serde_json::Value =
            serde_json::from_slice(&fs::read(fixture.join("manifest.json")).unwrap()).unwrap();
        let fasta_path = fixture.join(manifest["fasta"].as_str().unwrap());
        assert_eq!(digest_file(&fasta_path).unwrap(), manifest["fasta_sha256"]);
        let records = fixture_fasta_records(&fasta_path);
        let sources = fixture_fasta_records(&root.join(manifest["source_fasta"].as_str().unwrap()));
        assert_eq!(records.len(), 3);
        assert_eq!(records.len(), manifest["records"].as_array().unwrap().len());
        let mut total = 0;
        for record in manifest["records"].as_array().unwrap() {
            let sequence = &records[record["id"].as_str().unwrap()];
            let source = &sources[record["accession"].as_str().unwrap()];
            let start = record["cds_start_1based"].as_u64().unwrap() as usize;
            let end = record["cds_end_1based"].as_u64().unwrap() as usize;
            assert_eq!(
                crate::digest_utils::sha256_hex_str(source),
                record["source_sequence_sha256"]
            );
            assert_eq!(sequence, &source[start - 1..end]);
            assert_eq!(sequence.len() as u64, record["length_bp"].as_u64().unwrap());
            assert_eq!(
                crate::digest_utils::sha256_hex_str(sequence),
                record["sequence_sha256"]
            );
            assert!(sequence.bytes().all(|base| b"ACGT".contains(&base)));
            total += sequence.len();
        }
        assert_eq!(total as u64, manifest["total_bases"].as_u64().unwrap());
    }

    fn fixture_fasta_records(path: &Path) -> BTreeMap<String, String> {
        let mut records = BTreeMap::new();
        for record in fs::read_to_string(path).unwrap().split('>').skip(1) {
            let mut lines = record.lines();
            let id = lines.next().unwrap().split_whitespace().next().unwrap();
            let sequence = lines
                .filter(|line| !line.starts_with(';'))
                .collect::<String>();
            assert!(
                records.insert(id.to_string(), sequence).is_none(),
                "duplicate FASTA id"
            );
        }
        records
    }

    #[test]
    fn tp73_blast_fixture_builds_inspects_and_finds_all_self_matches() {
        let _blast_tools = tutorial_blast_tools();
        let skipped = check_optional_blast_runtime_with(probe_blast_tool, || {
            let fasta = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("test_files/fixtures/blast_tp73_isoforms/cds.fasta");
            let records = fixture_fasta_records(&fasta);
            let temp = TempDir::new().unwrap();
            let database = temp.path().join("tp73");
            let run = |command: &mut Command| -> Result<String, String> {
                let output = command.output().map_err(|error| error.to_string())?;
                if !output.status.success() {
                    return Err(format!(
                        "{command:?} failed: {}",
                        String::from_utf8_lossy(&output.stderr)
                    ));
                }
                String::from_utf8(output.stdout).map_err(|error| error.to_string())
            };
            run(Command::new(crate::genomes::DEFAULT_MAKEBLASTDB_BIN)
                .arg("-in")
                .arg(&fasta)
                .args([
                    "-dbtype",
                    "nucl",
                    "-parse_seqids",
                    "-blastdb_version",
                    "5",
                    "-out",
                ])
                .arg(&database))?;
            let info = run(Command::new(crate::genomes::DEFAULT_BLASTDBCMD_BIN)
                .arg("-db")
                .arg(&database)
                .arg("-info"))?;
            assert!(info.contains("3 sequences"), "{info}");
            let hits = run(Command::new(crate::genomes::DEFAULT_BLASTN_BIN)
                .args(["-task", "megablast", "-dust", "no", "-query"])
                .arg(&fasta)
                .arg("-db")
                .arg(&database)
                .args([
                    "-outfmt",
                    "6 qseqid sseqid pident length qstart qend sstart send",
                ]))?;
            for (id, sequence) in records {
                assert!(
                    hits.lines().any(|line| {
                        let fields = line.split_whitespace().collect::<Vec<_>>();
                        fields.len() == 8
                            && fields[0].trim_start_matches("lcl|") == id
                            && fields[1].trim_start_matches("lcl|") == id
                            && fields[2].parse::<f64>().ok() == Some(100.0)
                            && fields[3].parse::<usize>().ok() == Some(sequence.len())
                            && fields[4] == "1"
                            && fields[5].parse::<usize>().ok() == Some(sequence.len())
                            && fields[6] == "1"
                            && fields[7].parse::<usize>().ok() == Some(sequence.len())
                    }),
                    "missing exact full-length self match for {id}: {hits}"
                );
            }
            Ok(())
        })
        .expect("installed BLAST+ must pass the TP73 fixture check");
        if let Some(reason) = skipped {
            eprintln!("{reason}");
        }
    }

    #[test]
    fn workflow_examples_region_homology_uses_real_isolated_blast_indexes() {
        let _outer_stub = crate::tool_overrides::ScopedToolOverrideGuard::set(
            crate::genomes::BLASTDBCMD_ENV_BIN,
            "__gentle_blastdbcmd_unavailable_test_stub__",
        );
        let _blast_tools = tutorial_blast_tools();
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "region_homology_promoter_modules_offline")
            .expect("synthetic region homology example");
        assert_eq!(loaded.example.test_mode, ExampleTestMode::OptionalBlast);
        let skipped = check_optional_blast_runtime_with(probe_blast_tool, || {
            let run_dir = TempDir::new().expect("temp run dir");
            run_example_workflow_in_dir(&loaded.example, Path::new("."), run_dir.path())
                .expect("synthetic region homology workflow should execute");
            let report: gentle_protocol::GenomicRegionHomologyScreenReport =
                serde_json::from_slice(
                    &fs::read(
                        run_dir
                            .path()
                            .join("artifacts/region_homology_demo/homology_report.json"),
                    )
                    .expect("read homology report"),
                )
                .expect("typed homology report");
            assert_eq!(report.targets.len(), 3);
            assert!(!report.alignment_rows.is_empty());
            assert!(
                report
                    .alignment_rows
                    .iter()
                    .all(|row| { row.query_projection.len() == report.query.sequence.len() })
            );
            assert!(report.loci.iter().any(|locus| {
                locus.orthology_evidence_id.as_deref() == Some("synthetic_declared_orthology")
            }));
            Ok(())
        })
        .expect("installed BLAST+ must execute the real fixture successfully");
        if let Some(reason) = skipped {
            eprintln!("{reason}");
        }
    }

    #[test]
    fn workflow_examples_isoform_protein_gel_demo_writes_svg() {
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "tp73_isoform_protein_gel_offline")
            .expect("isoform protein gel demo should exist");
        let run_dir = TempDir::new().expect("temp run dir");
        run_example_workflow_in_dir(&loaded.example, Path::new("."), run_dir.path())
            .expect("tp73 protein-gel workflow should execute");
        let svg_path = run_dir.path().join("exports/tp73_isoform_protein_gel.svg");
        assert!(svg_path.exists());
        let svg = fs::read_to_string(&svg_path).expect("read protein gel demo svg");
        assert!(svg.contains("Protein Gel Preview"));
        assert!(svg.contains("Protein Ladder 10-100 kDa"));
        assert!(svg.contains("Selection notes"));
    }

    #[test]
    fn workflow_examples_isoform_protein_2d_gel_demo_writes_svg() {
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "tp73_isoform_protein_2d_gel_offline")
            .expect("isoform protein 2D gel demo should exist");
        let run_dir = TempDir::new().expect("temp run dir");
        run_example_workflow_in_dir(&loaded.example, Path::new("."), run_dir.path())
            .expect("tp73 protein 2D gel workflow should execute");
        let svg_path = run_dir
            .path()
            .join("exports/tp73_isoform_protein_2d_gel.svg");
        assert!(svg_path.exists());
        let svg = fs::read_to_string(&svg_path).expect("read tp73 protein 2D gel svg");
        assert!(svg.contains("Protein 2D Gel Preview"));
        assert!(svg.contains("Protein Ladder 10-100 kDa"));
        assert!(svg.contains("Selection notes"));
        assert!(svg.contains("Spot details"));
    }

    #[test]
    fn workflow_examples_trypsin_digest_gel_demo_writes_svg() {
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "tp73_variant1_trypsin_digest_gel_offline")
            .expect("tp73 trypsin digest gel example should exist");
        let run_dir = TempDir::new().expect("temp run dir");
        run_example_workflow_in_dir(&loaded.example, Path::new("."), run_dir.path())
            .expect("tp73 trypsin digest workflow should execute");
        let svg_path = run_dir
            .path()
            .join("exports/tp73_variant1_trypsin_digest_gel.svg");
        assert!(svg_path.exists());
        let svg = fs::read_to_string(&svg_path).expect("read tp73 trypsin digest gel svg");
        assert!(svg.contains("Protein Gel Preview"));
        assert!(svg.contains("Proteases: Trypsin"));
        assert!(svg.contains("Peptides shown"));
    }

    #[test]
    fn workflow_examples_patz1_locus_evidence_preserves_visual_evidence_classes() {
        let _serial = lock_jaspar_registry_for_test();
        crate::tf_motifs::reload_builtin_for_test();
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "patz1_gene_locus_evidence_offline")
            .expect("PATZ1 locus-evidence example should exist");
        let run_dir = TempDir::new().expect("temp run dir");
        run_example_workflow_in_dir(&loaded.example, Path::new("."), run_dir.path())
            .expect("PATZ1 locus-evidence workflow should execute");

        let svg_path = run_dir.path().join("patz1_gene_locus_evidence.svg");
        let svg = fs::read_to_string(&svg_path).expect("read PATZ1 locus-evidence SVG");
        for marker in [
            "gentle.gene_locus_evidence_display.v1",
            "data-gentle-probe-class=\"psr\"",
            "data-gentle-probe-class=\"juc\"",
            "data-gentle-probe-effect-contrast=\"TAp73alpha_minus_GFP\"",
            "data-gentle-probe-effect-contrast=\"DNp73beta_minus_GFP\"",
            "data-gentle-probe-evidence-lane=\"abundance\"",
            "data-gentle-probe-evidence-lane=\"differential\"",
            "data-gentle-occupancy-group=\"saos2\"",
            "data-gentle-occupancy-group=\"skmel29\"",
            "data-gentle-motif-track=\"MA0861.2\"",
            "data-gentle-provenance-source",
            "Clariom evidence: abundance/splice geometry and differential activity",
        ] {
            assert!(svg.contains(marker), "expected SVG marker {marker}");
        }
        assert!(svg.contains("31326038") && svg.contains("31325801"));
        assert!(!svg.contains("Probe evidence report targets sequence"));
        let snapshot_path =
            "artifacts/patz1_gene_locus_evidence_offline/patz1_gene_locus_evidence.svg";
        let committed = fs::read(tutorial_output_dir().join(snapshot_path))
            .expect("read committed PATZ1 locus-evidence SVG");
        assert!(
            tutorial_generated_bytes_equal(
                snapshot_path,
                &committed,
                normalize_retained_tutorial_artifact_text(&svg).as_bytes(),
            ),
            "PATZ1 tutorial snapshot must match the current bundled motif matrices; regenerate tutorial artifacts after model updates"
        );
    }

    #[test]
    fn workflow_examples_portable_genomic_regions_round_trip_and_render_offline() {
        let _serial = lock_jaspar_registry_for_test();
        crate::tf_motifs::reload_builtin_for_test();
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "portable_genomic_regions_offline")
            .expect("portable genomic-region example should exist");
        let run_dir = TempDir::new().expect("temp run dir");
        run_example_workflow_in_dir(&loaded.example, Path::new("."), run_dir.path())
            .expect("portable genomic-region workflow should execute");

        let artifact_dir = run_dir.path().join("artifacts");
        let set: gentle_protocol::GenomicRegionSet = serde_json::from_slice(
            &fs::read(artifact_dir.join("portable_genomic_regions.region_set.json"))
                .expect("read region-set JSON"),
        )
        .expect("parse region-set JSON");
        assert_eq!(set.schema, gentle_protocol::GENOMIC_REGION_SET_SCHEMA);
        assert_eq!(set.regions.len(), 3);
        let methods = set
            .regions
            .iter()
            .map(|region| region.selection_method.as_str())
            .collect::<BTreeSet<_>>();
        assert_eq!(
            methods,
            BTreeSet::from([
                "manual_span",
                "ensembl_regulatory_feature",
                "cutrun_support_window",
            ])
        );
        assert!(set.regions.iter().all(|region| {
            region.interval.reference.species_scientific_name.as_deref() == Some("Homo sapiens")
                && region.interval.reference.assembly_name == "GRCh38"
                && region.interval.reference.contig_name == "7"
        }));

        let bed = fs::read(artifact_dir.join("portable_genomic_regions.bed"))
            .expect("read region-set BED");
        assert_eq!(
            std::str::from_utf8(&bed)
                .expect("BED UTF-8")
                .lines()
                .count(),
            3
        );
        let manifest: gentle_protocol::GenomicRegionBedManifest = serde_json::from_slice(
            &fs::read(artifact_dir.join("portable_genomic_regions.bed.manifest.json"))
                .expect("read BED manifest"),
        )
        .expect("parse BED manifest");
        assert_eq!(manifest.region_set, set);
        assert_eq!(
            manifest.bed_sha256,
            crate::digest_utils::sha256_prefixed_bytes(&bed)
        );

        let svg = fs::read_to_string(artifact_dir.join("portable_genomic_regions.locus.svg"))
            .expect("read locus SVG");
        for marker in [
            "data-gentle-saved-region-section=\"true\"",
            "data-gentle-region-selection-method=\"manual_span\"",
            "data-gentle-region-selection-method=\"ensembl_regulatory_feature\"",
            "data-gentle-region-selection-method=\"cutrun_support_window\"",
            "data-gentle-occupancy-group=\"synthetic_tp73_occupancy\"",
            "data-gentle-regulatory-score-track=\"tp73_jaspar\"",
            "data-gentle-transcript=",
            "data-gentle-cds=",
            "data-gentle-overlay-row=",
        ] {
            assert!(svg.contains(marker), "expected SVG marker {marker}");
        }
    }

    #[test]
    fn workflow_examples_regulatory_fragment_panel_is_bounded_read_only_and_replayable() {
        use crate::engine::{
            RegulatoryFragmentEvidenceDimensionKind as Dimension,
            RegulatoryFragmentEvidenceState as State, RegulatoryFragmentPanelPlan,
        };

        let _serial = lock_jaspar_registry_for_test();
        crate::tf_motifs::reload_builtin_for_test();
        let repo_root = Path::new(env!("CARGO_MANIFEST_DIR"));
        let examples = load_workflow_examples(&example_dir()).expect("load examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "regulatory_fragment_panel_planning_offline")
            .expect("regulatory panel tutorial exists");
        let run_dir = TempDir::new().expect("isolated tutorial run");
        let mut rewritten =
            rewrite_example_paths_for_execution(&loaded.example, repo_root, run_dir.path())
                .expect("rewrite tutorial input/output paths");
        let planning_op = rewritten
            .workflow
            .ops
            .pop()
            .expect("final planning operation");
        let Operation::PlanRegulatoryFragmentPanel { request, path } = &planning_op else {
            panic!("tutorial must end with the shared read-only planner");
        };
        assert_eq!(
            request.helper_catalog_path.as_deref(),
            Some(
                resolve_input_path(
                    "docs/examples/assets/promoter_reporter_panel_demo_helper_vectors.json",
                    repo_root,
                )
                .as_str()
            )
        );
        let artifact_dir = run_dir.path().join("artifacts");
        let plan_path = artifact_dir.join("regulatory_fragment_panel.plan.json");
        assert_eq!(path.as_deref().map(Path::new), Some(plan_path.as_path()));

        let mut engine = GentleEngine::from_state(ProjectState::default());
        engine
            .apply_workflow(rewritten.workflow)
            .expect("prepare offline tutorial");
        let before = serde_json::to_vec(engine.state()).expect("prepared state");
        engine
            .apply(planning_op.clone())
            .expect("plan tutorial panel");
        let bytes = fs::read(&plan_path).expect("plan stays inside tutorial run directory");
        let plan: RegulatoryFragmentPanelPlan = serde_json::from_slice(&bytes).expect("plan JSON");
        assert_eq!(plan.members.len(), 8);
        assert_eq!(plan.contrasts.len(), 6);
        assert!(plan.uncovered_questions.is_empty());
        assert_eq!(
            plan.contrasts
                .iter()
                .map(|row| row.question)
                .collect::<BTreeSet<_>>(),
            plan.request
                .questions
                .iter()
                .copied()
                .collect::<BTreeSet<_>>()
        );
        assert!(plan.approval_required);
        assert!(plan.materialization_supported);

        // Every declared geometry occurs exactly once, with no implicit spacer or orientation.
        for geometry in plan
            .request
            .reference_combination
            .iter()
            .chain(&plan.request.requested_variants)
        {
            let matches = plan
                .members
                .iter()
                .filter(|member| {
                    member.instances.len() == geometry.instances.len()
                        && member.instances.iter().zip(&geometry.instances).all(
                            |(actual, expected)| {
                                actual.fragment_id == expected.fragment_id
                                    && actual.orientation == expected.orientation
                                    && actual.spacer_before == expected.spacer_before
                            },
                        )
                })
                .count();
            assert_eq!(matches, 1, "geometry {}", geometry.variant_id);
        }
        let spacers = plan
            .members
            .iter()
            .flat_map(|member| &member.instances)
            .filter(|instance| !instance.spacer_before.is_empty())
            .collect::<Vec<_>>();
        assert_eq!(spacers.len(), 1);
        assert_eq!(spacers[0].fragment_id, "partner_b");
        assert_eq!(spacers[0].spacer_before, "GCGCGC");
        assert_eq!(plan.evidence_dimensions.len(), 8);
        for (kind, expected) in [
            (Dimension::ReferenceGenomicUniqueness, State::Evaluated),
            (Dimension::PanelSequenceSimilarity, State::Evaluated),
            (Dimension::RepeatsAndLowComplexity, State::Evaluated),
            (Dimension::PairSpecificJunctionUniqueness, State::Evaluated),
            (Dimension::RestrictionAndCloningRisk, State::Evaluated),
            (Dimension::EnsemblRegulatoryOverlap, State::NotEvaluated),
            (Dimension::TfbsModelScoreContext, State::NotEvaluated),
            (Dimension::CutrunAndChromatinContext, State::NotEvaluated),
        ] {
            let lane = plan
                .evidence_dimensions
                .iter()
                .find(|lane| lane.kind == kind)
                .expect("all eight evidence lanes retained");
            assert_eq!(lane.state, expected, "{kind:?}");
        }
        let svg_path = artifact_dir.join("regulatory_fragment_panel.plan.svg");
        engine
            .apply(Operation::RenderRegulatoryFragmentPanelSvg {
                plan: Box::new(plan.clone()),
                path: display_path(&svg_path),
            })
            .expect("render the JSON-round-tripped plan with its original digest");
        let svg = fs::read_to_string(&svg_path).expect("read plan figure");
        assert!(svg.contains("gentle.regulatory_fragment_panel_plan.v1"));
        assert!(svg.contains("Independent evidence lanes"));
        engine
            .apply(planning_op)
            .expect("repeat identical planning");
        assert_eq!(fs::read(plan_path).expect("replayed artifact"), bytes);
        assert_eq!(
            serde_json::to_vec(engine.state()).expect("final state"),
            before
        );
        let locus = fs::read_to_string(artifact_dir.join("regulatory_fragment_panel.locus.svg"))
            .expect("retained locus figure");
        for id in ["candidate_a_roi", "partner_b_roi", "minimal_promoter_roi"] {
            assert!(locus.contains(id), "saved region {id} is displayed");
        }
    }

    #[test]
    fn patz1_probe_fixture_digest_matches_retained_tutorial_provenance() {
        let report: TranscriptAssayPanelReport = serde_json::from_slice(
            &fs::read(tutorial_output_dir().join(
                "artifacts/patz1_transcript_assay_panels_cli/artifacts/patz1_routine_common_region_screen.report.json",
            ))
            .expect("read retained common-region report"),
        )
        .expect("parse retained common-region report");
        assert_eq!(report.provenance.junction_sources.len(), 1);
        for source in &report.provenance.junction_sources {
            let bytes = fs::read(source.path.as_deref().expect("bound evidence path"))
                .expect("read synthetic probe evidence");
            assert_eq!(
                crate::digest_utils::sha256_prefixed_bytes(&bytes),
                source.sha256.as_deref().expect("bound evidence digest"),
                "PATZ1 input bytes must match retained provenance; preserve the fixture's LF checkout rule in .gitattributes"
            );
        }
    }

    #[test]
    fn retained_panel_baselines_keep_valid_historical_provenance_and_hashes() {
        let root = tutorial_output_dir();
        let ledger: Value =
            serde_json::from_slice(&fs::read(root.join("report.json")).unwrap()).unwrap();
        for path in HISTORICAL_PANEL_REPORTS {
            let bytes = fs::read(root.join(path)).expect("read historical panel baseline");
            assert!(
                tutorial_panel_comparison_value(&bytes, false).is_some(),
                "{path}"
            );
            assert_eq!(
                ledger["file_checksums"][path].as_str(),
                Some(crate::digest_utils::sha256_hex_bytes(&bytes).as_str()),
                "historical bytes must retain their own checksum; preserve the LF checkout rule for {path}"
            );
        }
    }

    #[test]
    fn workflow_examples_patz1_endpoint_and_sybr_panels_are_explicit_and_primer_only() {
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| {
                loaded.example.id == "patz1_endpoint_sybr_transcript_assay_panel_offline"
            })
            .expect("PATZ1 endpoint/SYBR example should exist");
        let run_dir = TempDir::new().expect("temp run dir");
        run_example_workflow_in_dir(&loaded.example, Path::new("."), run_dir.path())
            .expect("PATZ1 endpoint/SYBR workflow should execute");

        let endpoint: TranscriptAssayPanelReport = serde_json::from_slice(
            &fs::read(
                run_dir
                    .path()
                    .join("artifacts/patz1_endpoint_end_matrix.report.json"),
            )
            .expect("read endpoint report"),
        )
        .expect("parse endpoint report");
        assert_eq!(endpoint.assay_kind, TranscriptAssayKind::EndpointRtPcr);
        assert_eq!(
            endpoint.completion_status,
            TranscriptAssayPanelCompletionStatus::Complete
        );
        assert_eq!(endpoint.max_amplicon_bp, 10_000);
        assert!(
            endpoint
                .selected_assays
                .iter()
                .all(|assay| { assay.probe.is_none() && assay.assay.is_none() })
        );
        assert!(
            endpoint
                .end_reactions
                .iter()
                .all(|reaction| reaction.status == "designed")
        );
        let band_sizes = endpoint
            .band_size_matrix
            .iter()
            .flat_map(|row| row.predicted_band_sizes_bp.iter().copied())
            .collect::<BTreeSet<_>>();
        assert!(
            band_sizes.len() >= 3,
            "expected isoform-resolving band sizes"
        );
        assert!(
            endpoint
                .warnings
                .iter()
                .any(|warning| warning.contains("reverse-transcription completeness"))
        );

        let sybr: TranscriptAssayPanelReport = serde_json::from_slice(
            &fs::read(
                run_dir
                    .path()
                    .join("artifacts/patz1_sybr_juc_panel.report.json"),
            )
            .expect("read SYBR report"),
        )
        .expect("parse SYBR report");
        assert_eq!(sybr.assay_kind, TranscriptAssayKind::SybrQpcr);
        assert!(
            sybr.selected_assays
                .iter()
                .all(|assay| { assay.probe.is_none() && assay.assay.is_none() })
        );
        assert!(
            sybr.junction_evaluations
                .iter()
                .any(|row| row.source_kind == "clariom_juc"
                    && row.status == "selected_spanning_assay")
        );
        assert!(!sybr.short_sybr_junction_assays.is_empty());

        for filename in [
            "patz1_endpoint_end_matrix.report.json",
            "patz1_sybr_juc_panel.report.json",
            "patz1_routine_common_region_screen.report.json",
        ] {
            let actual = fs::read_to_string(run_dir.path().join("artifacts").join(filename))
                .expect("read fresh PATZ1 report");
            let expected = fs::read(
                tutorial_output_dir()
                    .join("artifacts/patz1_transcript_assay_panels_cli/artifacts")
                    .join(filename),
            )
            .expect("read retained PATZ1 report");
            assert!(
                tutorial_generated_bytes_equal(
                    &format!("artifacts/patz1_transcript_assay_panels_cli/artifacts/{filename}"),
                    &expected,
                    normalize_retained_tutorial_artifact_text(&actual).as_bytes(),
                ),
                "PATZ1 report {filename} must match the retained tutorial, including input hashes"
            );
        }
    }

    #[test]
    fn workflow_examples_simple_pcr_primer_design_exports_figure_and_report() {
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "simple_pcr_primer_design_offline")
            .expect("simple PCR primer-design example should exist");
        let run_dir = TempDir::new().expect("temp run dir");
        run_example_workflow_in_dir(&loaded.example, Path::new("."), run_dir.path())
            .expect("simple PCR primer-design workflow should execute");
        let report_path = run_dir
            .path()
            .join("artifacts/simple_pcr_demo_primers.report.json");
        let figure_path = run_dir
            .path()
            .join("artifacts/simple_pcr_demo_primers.protocol.svg");
        assert!(report_path.exists());
        assert!(figure_path.exists());
        let figure = fs::read_to_string(&figure_path).expect("read simple PCR figure");
        assert!(figure.contains("data-protocol-id=\"pcr.assay.pair\""));
        assert!(figure.contains("Primer Constraints"));
        assert!(figure.contains("Product"));
        let report: serde_json::Value = serde_json::from_str(
            &fs::read_to_string(&report_path).expect("read simple PCR report"),
        )
        .expect("parse simple PCR report");
        assert_eq!(
            report["schema"].as_str(),
            Some("gentle.primer_design_report.v1")
        );
        assert_eq!(report["template"].as_str(), Some("simple_pcr_template"));
        assert_eq!(report["pair_count"].as_u64(), Some(5));
    }

    #[test]
    fn workflow_examples_tp73_cutrun_release_proof_writes_artifacts_and_features() {
        let _serial = lock_jaspar_registry_for_test();
        crate::tf_motifs::reload_builtin_for_test();
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "tp73_genome_evidence_viewer_release_proof")
            .expect("TP73 evidence-viewer proof example should exist");
        let run_dir = TempDir::new().expect("temp run dir");
        let state =
            run_example_workflow_for_project_state(&loaded.example, Path::new("."), run_dir.path())
                .expect("TP73 evidence-viewer proof workflow should execute");

        for relative in [
            "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.linear.svg",
            "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.splicing.expert.svg",
            "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.tfbs_score_tracks.svg",
            "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.repeat_materialization.json",
            "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.tfbs_score_tracks.json",
            "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.cutrun_regulatory_support.json",
            "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.cutrun_coverage.tsv",
            "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.cutrun_cut_sites.tsv",
            "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.cutrun_fragments.tsv",
        ] {
            let path = run_dir.path().join(relative);
            assert!(path.exists(), "expected workflow artifact {relative}");
            assert!(
                path.metadata().expect("artifact metadata").len() > 0,
                "expected non-empty workflow artifact {relative}"
            );
        }

        let repeat_report: serde_json::Value = serde_json::from_str(
            &fs::read_to_string(run_dir.path().join(
                "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.repeat_materialization.json",
            ))
            .expect("read repeat materialization report"),
        )
        .expect("parse repeat materialization report");
        assert_eq!(
            repeat_report["schema"].as_str(),
            Some("gentle.repeat_feature_materialization.v1")
        );
        assert_eq!(repeat_report["added_feature_count"].as_u64(), Some(3));
        assert_eq!(repeat_report["matched_repeat_count"].as_u64(), Some(3));

        let engine = GentleEngine::from_state(state.clone());
        let anchor = engine
            .sequence_genome_anchor_summary("tp73_evidence_viewer")
            .expect("TP73 proof sequence should keep its genome anchor");
        assert_eq!(anchor.genome_id, "GRCh38.p14");
        assert_eq!(anchor.chromosome, "1");
        assert_eq!(anchor.start_1based, 3652516);
        assert_eq!(anchor.end_1based, 3736201);

        let cutrun_reads = engine
            .get_cutrun_read_report("tp73_release_smoke_reads")
            .expect("offline TP73 CUT&RUN read report");
        assert_eq!(cutrun_reads.total_units, 4);
        assert_eq!(cutrun_reads.mapped_units, 4);
        assert_eq!(cutrun_reads.concordant_pair_count, 4);
        assert_eq!(cutrun_reads.fragment_count, 4);
        assert_eq!(cutrun_reads.support_clusters.len(), 2);

        let cutrun_support: serde_json::Value = serde_json::from_str(
            &fs::read_to_string(run_dir.path().join(
                "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.cutrun_regulatory_support.json",
            ))
            .expect("read CUT&RUN regulatory-support report"),
        )
        .expect("parse CUT&RUN regulatory-support report");
        assert_eq!(
            cutrun_support["schema"].as_str(),
            Some("gentle.cutrun_regulatory_support.v1")
        );
        assert_eq!(
            cutrun_support["evidence_sources"].as_array().map(Vec::len),
            Some(2)
        );
        assert_eq!(
            cutrun_support["support_windows"].as_array().map(Vec::len),
            Some(2)
        );
        assert!(
            cutrun_support["catalog_path"]
                .as_str()
                .is_some_and(|path| path.ends_with("assets/cutrun.json"))
        );

        let has_qualifier =
            |row: &gentle_protocol::SequenceFeatureQueryRow, key: &str, expected: &str| {
                row.qualifiers
                    .get(key)
                    .map(|values| values.iter().any(|value| value == expected))
                    .unwrap_or(false)
            };
        let repeat_query = engine
            .query_sequence_features(SequenceFeatureQuery {
                seq_id: "tp73_evidence_viewer".to_string(),
                include_qualifiers: true,
                qualifier_filters: vec![SequenceFeatureQualifierFilter {
                    key: "gentle_generated".to_string(),
                    value_contains: Some("ucsc_rmsk".to_string()),
                    ..SequenceFeatureQualifierFilter::default()
                }],
                limit: Some(10),
                ..SequenceFeatureQuery::default()
            })
            .expect("agent-facing repeat feature query should execute");
        assert_eq!(repeat_query.matched_count, 3);
        assert!(repeat_query.rows.iter().any(|row| {
            has_qualifier(row, "rmsk_class", "SINE")
                && has_qualifier(row, "rmsk_family", "Alu")
                && row.qualifiers.contains_key("score")
                && row.qualifiers.contains_key("rmsk_divergence_percent")
        }));
        let array_query = engine
            .query_sequence_features(SequenceFeatureQuery {
                seq_id: "tp73_evidence_viewer".to_string(),
                include_qualifiers: true,
                qualifier_filters: vec![SequenceFeatureQualifierFilter {
                    key: "gentle_track_source".to_string(),
                    value_contains: Some("Array".to_string()),
                    ..SequenceFeatureQualifierFilter::default()
                }],
                limit: Some(10),
                ..SequenceFeatureQuery::default()
            })
            .expect("agent-facing array feature query should execute");
        assert_eq!(array_query.matched_count, 4);
        assert!(array_query.rows.iter().any(|row| {
            has_qualifier(row, "gentle_array_contrast", "AdTAp73alpha-AdGFP")
                && has_qualifier(row, "feature_id", "PSR_TP73_0001")
                && row.qualifiers.contains_key("logFC")
                && row.qualifiers.contains_key("adj_P_Val")
                && row.qualifiers.contains_key("transcript_cluster_id")
                && row.qualifiers.contains_key("exon_id")
                && row
                    .qualifiers
                    .contains_key("gentle_array_projection_status")
        }));
        let bed_query = engine
            .query_sequence_features(SequenceFeatureQuery {
                seq_id: "tp73_evidence_viewer".to_string(),
                include_qualifiers: true,
                qualifier_filters: vec![SequenceFeatureQualifierFilter {
                    key: "gentle_track_source".to_string(),
                    value_contains: Some("BED".to_string()),
                    ..SequenceFeatureQualifierFilter::default()
                }],
                limit: Some(10),
                ..SequenceFeatureQuery::default()
            })
            .expect("agent-facing BED feature query should execute");
        assert_eq!(bed_query.matched_count, 2);
        assert!(bed_query.rows.iter().any(|row| {
            has_qualifier(
                row,
                "gentle_track_name",
                "tp73_release_smoke_synthetic peaks",
            ) && has_qualifier(row, "score", "650.000000")
                && has_qualifier(row, "bed_strand", "+")
                && row.qualifiers.contains_key("gentle_track_file")
        }));

        let dna = state
            .sequences
            .get("tp73_evidence_viewer")
            .expect("TP73 proof sequence should be present");
        let repeat_count = dna
            .features()
            .iter()
            .filter(|feature| {
                first_qualifier(feature, "gentle_generated").as_deref() == Some("ucsc_rmsk")
            })
            .count();
        assert_eq!(repeat_count, 3);

        let array_features = dna
            .features()
            .iter()
            .filter(|feature| {
                first_qualifier(feature, "gentle_track_source").as_deref() == Some("Array")
            })
            .collect::<Vec<_>>();
        assert_eq!(array_features.len(), 4);
        let array_contrasts = array_features
            .iter()
            .filter_map(|feature| first_qualifier(feature, "gentle_array_contrast"))
            .collect::<HashSet<_>>();
        assert_eq!(
            array_contrasts,
            HashSet::from([
                "AdTAp73alpha-AdGFP".to_string(),
                "AdTAp73beta-AdGFP".to_string(),
            ])
        );
        assert!(array_features.iter().any(|feature| {
            first_qualifier(feature, "gentle_track_source").as_deref() == Some("Array")
                && first_qualifier(feature, "gentle_array_dataset").as_deref()
                    == Some("E-MTAB-14704")
                && first_qualifier(feature, "feature_id").as_deref() == Some("PSR_TP73_0001")
                && first_qualifier(feature, "logFC").is_some()
        }));

        let bed_features = dna
            .features()
            .iter()
            .filter(|feature| {
                first_qualifier(feature, "gentle_track_source").as_deref() == Some("BED")
                    && first_qualifier(feature, "gentle_track_name").as_deref()
                        == Some("tp73_release_smoke_synthetic peaks")
            })
            .collect::<Vec<_>>();
        assert_eq!(bed_features.len(), 2);
        let bed_scores = bed_features
            .iter()
            .filter_map(|feature| first_qualifier(feature, "score"))
            .collect::<HashSet<_>>();
        assert_eq!(
            bed_scores,
            HashSet::from(["540.000000".to_string(), "650.000000".to_string()])
        );
        assert!(bed_features.iter().any(|feature| {
            first_qualifier(feature, "gentle_track_source").as_deref() == Some("BED")
                && first_qualifier(feature, "gentle_track_name").as_deref()
                    == Some("tp73_release_smoke_synthetic peaks")
                && first_qualifier(feature, "score").as_deref() == Some("650.000000")
        }));
        assert!(dna.features().iter().any(|feature| {
            feature.kind.to_string().eq_ignore_ascii_case("TFBS")
                || first_qualifier(feature, "gentle_generated").as_deref() == Some("tfbs_scan")
        }));

        let linear_svg = fs::read_to_string(
            run_dir
                .path()
                .join("artifacts/tp73_evidence_viewer/tp73_evidence_viewer.linear.svg"),
        )
        .expect("read TP73 linear evidence SVG");
        assert!(linear_svg.contains("data-gentle-role=\"linear-evidence-legend-panel\""));
        assert!(linear_svg.contains("kinked arrow marks transcription start site"));
        assert!(linear_svg.contains("TFBS motif hits: thin green blocks"));
        assert!(
            linear_svg.contains("External evidence tracks: BED/other imported evidence is grey")
        );
        assert!(linear_svg.contains("Array E-MTAB-14704 AdTAp73alpha-AdGFP"));
        assert!(
            linear_svg.contains("tp73_release_smoke_synthetic"),
            "CUT&RUN dataset is absent from the external-evidence legend"
        );
        assert!(
            linear_svg.contains("tp73_release_smoke.peaks.bed"),
            "CUT&RUN projected-file provenance is absent from the external-evidence legend"
        );
        assert!(linear_svg.contains("Provenance: sequence NC_000001"));
        assert!(linear_svg.contains("data-gentle-role=\"linear-transcription-start-halo\""));

        let tfbs_report: serde_json::Value = serde_json::from_str(
            &fs::read_to_string(run_dir.path().join(
                "artifacts/tp73_evidence_viewer/tp73_evidence_viewer.tfbs_score_tracks.json",
            ))
            .expect("read TFBS score-track report"),
        )
        .expect("parse TFBS score-track report");
        assert_eq!(
            tfbs_report["schema"].as_str(),
            Some("gentle.tfbs_score_tracks.v1")
        );
        assert_eq!(tfbs_report["seq_id"].as_str(), Some("tp73_evidence_viewer"));
        assert_eq!(tfbs_report["target_kind"].as_str(), Some("seq_id"));
        assert_eq!(
            tfbs_report["target_label"].as_str(),
            Some("tp73_evidence_viewer")
        );
        assert_eq!(tfbs_report["view_start_0based"].as_u64(), Some(0));
        assert_eq!(
            tfbs_report["view_end_0based_exclusive"].as_u64(),
            Some(1200)
        );
        let motifs_requested = tfbs_report["motifs_requested"]
            .as_array()
            .expect("TFBS score-track report should list requested motifs")
            .iter()
            .filter_map(serde_json::Value::as_str)
            .collect::<Vec<_>>();
        assert_eq!(motifs_requested, vec!["TP73", "TP53", "TP63"]);
        let tfbs_tracks = tfbs_report["tracks"]
            .as_array()
            .expect("TFBS score-track report should contain tracks");
        assert_eq!(tfbs_tracks.len(), 3);
        let tfbs_track_names = tfbs_tracks
            .iter()
            .filter_map(|track| track["tf_name"].as_str())
            .collect::<HashSet<_>>();
        assert_eq!(tfbs_track_names, HashSet::from(["TP73", "TP53", "TP63"]));
        for track in tfbs_tracks {
            let scored_window_count = track["scored_window_count"]
                .as_u64()
                .expect("TFBS track should expose scored_window_count");
            assert!(scored_window_count > 0);
            assert_eq!(track["track_start_0based"].as_u64(), Some(0));
            assert_eq!(
                track["forward_scores"].as_array().map(Vec::len),
                Some(scored_window_count as usize)
            );
            assert_eq!(
                track["reverse_scores"].as_array().map(Vec::len),
                Some(scored_window_count as usize)
            );
            assert!(
                track["top_peaks"]
                    .as_array()
                    .map(|peaks| !peaks.is_empty())
                    .unwrap_or(false),
                "TFBS score-track should expose at least one peak per motif"
            );
        }
        let tfbs_svg = fs::read_to_string(
            run_dir
                .path()
                .join("artifacts/tp73_evidence_viewer/tp73_evidence_viewer.tfbs_score_tracks.svg"),
        )
        .expect("read TFBS score-track SVG");
        assert!(tfbs_svg.contains("target=tp73_evidence_viewer | span=0..1200"));
        assert!(tfbs_svg.contains("data-gentle-role=\"tfbs-score-track-logo\""));
        assert!(tfbs_svg.contains("TP73 (MA0861.2)"));
        assert!(tfbs_svg.contains("TP53 (MA0106.3)"));
        assert!(tfbs_svg.contains("TP63 (MA0525.2)"));
        assert!(state.display.show_repeat_features);
        assert!(state.display.show_array_features);
        assert!(state.display.show_tfbs);
    }

    #[test]
    fn workflow_examples_online_mode_opt_in() {
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        if !online_example_tests_enabled() {
            return;
        }
        let repo_root = Path::new(".");
        for loaded in &examples {
            if loaded.example.test_mode != ExampleTestMode::Online {
                continue;
            }
            validate_example_required_files(&loaded.example, repo_root)
                .expect("required files must be present");
            run_example_workflow(&loaded.example).expect("online example should execute");
        }
    }

    #[test]
    fn online_example_tests_skip_remote_override_wins() {
        let _env_lock = TEST_ENV_LOCK.lock().expect("env lock");
        let _online = EnvVarGuard::set(ONLINE_EXAMPLE_TEST_ENV, "1");
        let _skip = EnvVarGuard::set(SKIP_REMOTE_TESTS_ENV, "1");
        assert!(
            !online_example_tests_enabled(),
            "GENTLE_SKIP_REMOTE_TESTS=1 should disable online tests even when GENTLE_TEST_ONLINE=1"
        );
    }

    #[test]
    fn tutorial_manifest_parses_and_validates() {
        let manifest =
            load_tutorial_manifest(&tutorial_manifest_path()).expect("load tutorial manifest");
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        validate_tutorial_manifest_against_examples(&manifest, &examples)
            .expect("manifest validates against examples");
        assert!(
            !manifest.chapters.is_empty(),
            "Expected at least one tutorial chapter"
        );
    }

    #[test]
    fn tutorial_gui_acceptance_contract_has_no_executable_text_fields() {
        fn assert_no_execution_keys(value: &serde_json::Value) {
            match value {
                serde_json::Value::Object(map) => {
                    for (key, child) in map {
                        assert!(
                            !matches!(key.as_str(), "command" | "exec" | "script" | "shell"),
                            "GUI acceptance contracts must not carry executable field '{key}'"
                        );
                        assert_no_execution_keys(child);
                    }
                }
                serde_json::Value::Array(values) => {
                    for child in values {
                        assert_no_execution_keys(child);
                    }
                }
                _ => {}
            }
        }

        let manifest =
            load_tutorial_manifest(&tutorial_manifest_path()).expect("load tutorial manifest");
        let acceptances = manifest
            .chapters
            .iter()
            .filter_map(|chapter| chapter.gui_acceptance.as_ref())
            .collect::<Vec<_>>();
        assert!(
            !acceptances.is_empty(),
            "at least one committed GUI acceptance contract"
        );
        for acceptance in acceptances {
            let value =
                serde_json::to_value(acceptance).expect("serialize GUI acceptance contract");
            assert_no_execution_keys(&value);
        }
    }

    #[test]
    fn tutorial_gui_acceptance_profile_rejects_unknown_values() {
        let manifest =
            load_tutorial_manifest(&tutorial_manifest_path()).expect("load tutorial manifest");
        let acceptance = manifest
            .chapters
            .iter()
            .find_map(|chapter| chapter.gui_acceptance.as_ref())
            .expect("at least one committed GUI acceptance contract");
        let mut value =
            serde_json::to_value(acceptance).expect("serialize GUI acceptance contract");
        value["profile"] = serde_json::json!("smkoe");

        let error = serde_json::from_value::<TutorialGuiAcceptance>(value)
            .expect_err("unknown GUI acceptance profile must be rejected");
        assert!(
            error.to_string().contains("unknown variant `smkoe`"),
            "unexpected profile error: {error}"
        );
    }

    #[test]
    fn tutorial_gui_acceptance_feature_targets_require_exact_binding() {
        for index in [None, Some("-1"), Some("00"), Some("0")] {
            let mut manifest = load_tutorial_manifest(&tutorial_manifest_path()).unwrap();
            let acceptance = manifest
                .chapters
                .iter_mut()
                .find_map(|chapter| chapter.gui_acceptance.as_mut())
                .unwrap();
            let step = acceptance
                .steps
                .iter_mut()
                .find(|step| !step.persists_project_state)
                .unwrap();
            step.window = "window.dna_viewer".into();
            step.target = "dna.feature_tree.row".into();
            step.interaction = TutorialGuiInteraction::Click;
            step.subject
                .insert("sequence".into(), "fixture_sequence".into());
            if let Some(index) = index {
                step.subject.insert("feature_index".into(), index.into());
            }
            let examples = load_workflow_examples(&example_dir()).unwrap();
            let result = validate_tutorial_manifest_against_examples(&manifest, &examples);
            if index == Some("0") {
                result.unwrap();
            } else {
                assert!(
                    result
                        .unwrap_err()
                        .contains("exact sequence/feature_index binding")
                );
            }
        }
    }

    #[test]
    fn tutorial_gui_acceptance_rejects_scientific_effect_without_before_and_after_facts() {
        let mut manifest =
            load_tutorial_manifest(&tutorial_manifest_path()).expect("load tutorial manifest");
        let acceptance = manifest
            .chapters
            .iter_mut()
            .find_map(|chapter| chapter.gui_acceptance.as_mut())
            .expect("at least one committed GUI acceptance contract");
        let step = acceptance
            .steps
            .iter_mut()
            .find(|step| step.scientific_effect)
            .expect("at least one scientific-effect GUI acceptance step");
        step.before = None;

        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let error = validate_tutorial_manifest_against_examples(&manifest, &examples)
            .expect_err("scientific-effect step without before facts must be rejected");
        assert!(
            error.contains("requires before and after fact expressions"),
            "unexpected validation error: {error}"
        );
    }

    #[test]
    fn tutorial_gui_acceptance_rejects_unknown_targets_and_persistence_mismatches() {
        let manifest =
            load_tutorial_manifest(&tutorial_manifest_path()).expect("load tutorial manifest");
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");

        let mut unknown = manifest.clone();
        unknown
            .chapters
            .iter_mut()
            .find_map(|chapter| chapter.gui_acceptance.as_mut())
            .expect("GUI acceptance")
            .steps[0]
            .target = "agent.command.input".to_string();
        let error = validate_tutorial_manifest_against_examples(&unknown, &examples)
            .expect_err("uncatalogued control must be rejected");
        assert!(error.contains("tutorial-ineligible target"), "{error}");

        let mut mismatched = manifest;
        let step = mismatched
            .chapters
            .iter_mut()
            .find_map(|chapter| chapter.gui_acceptance.as_mut())
            .expect("GUI acceptance")
            .steps
            .iter_mut()
            .find(|step| step.persists_project_state)
            .expect("persistent GUI acceptance step");
        step.persists_project_state = false;
        let error = validate_tutorial_manifest_against_examples(&mismatched, &examples)
            .expect_err("incorrect persistence declaration must be rejected");
        assert!(
            error.contains("persists_project_state=false disagrees"),
            "{error}"
        );
    }

    #[test]
    fn tutorial_gui_acceptance_window_checks_are_visual_not_scientific() {
        let mut manifest = load_tutorial_manifest(&tutorial_manifest_path()).unwrap();
        let examples = load_workflow_examples(&example_dir()).unwrap();
        let step = manifest
            .chapters
            .iter_mut()
            .filter_map(|chapter| chapter.gui_acceptance.as_mut())
            .flat_map(|acceptance| acceptance.steps.iter_mut())
            .find(|step| step.scientific_effect)
            .unwrap();
        step.verifiers = vec![TutorialGuiVerifier::DnaWindows {
            seq_ids: vec!["toy".into()],
        }];
        assert!(
            validate_tutorial_manifest_against_examples(&manifest, &examples)
                .unwrap_err()
                .contains("requires at least one engine/report/artifact/state verifier")
        );
        let step = &manifest
            .chapters
            .iter()
            .find_map(|chapter| chapter.gui_acceptance.as_ref())
            .unwrap()
            .steps[0];
        for ids in [vec![], vec!["".into()], vec!["toy".into(), "toy".into()]] {
            assert!(
                validate_tutorial_gui_verifier(
                    "test",
                    step,
                    &TutorialGuiVerifier::DnaWindows { seq_ids: ids }
                )
                .is_err()
            );
        }
    }

    #[test]
    fn tutorial_gui_acceptance_rejects_vacuous_report_verifiers() {
        let mut manifest =
            load_tutorial_manifest(&tutorial_manifest_path()).expect("load tutorial manifest");
        let report_verifier = manifest
            .chapters
            .iter_mut()
            .filter_map(|chapter| chapter.gui_acceptance.as_mut())
            .flat_map(|acceptance| acceptance.steps.iter_mut())
            .flat_map(|step| step.verifiers.iter_mut())
            .find(|verifier| matches!(verifier, TutorialGuiVerifier::Report { .. }))
            .expect("report verifier");
        let TutorialGuiVerifier::Report {
            required_fields,
            assertions,
            ..
        } = report_verifier
        else {
            unreachable!()
        };
        required_fields.clear();
        assertions.clear();

        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let error = validate_tutorial_manifest_against_examples(&manifest, &examples)
            .expect_err("vacuous report verifier must be rejected");
        assert!(
            error.contains("must declare required_fields or assertions"),
            "{error}"
        );
    }

    fn tutorial_json_path<'a>(
        value: &'a serde_json::Value,
        path: &str,
    ) -> Option<&'a serde_json::Value> {
        path.split('.')
            .try_fold(value, |current, segment| match current {
                serde_json::Value::Object(map) => map.get(segment),
                serde_json::Value::Array(values) => segment
                    .parse::<usize>()
                    .ok()
                    .and_then(|index| values.get(index)),
                _ => None,
            })
    }

    fn tutorial_numeric_comparison(actual: f64, op: &str, expected: f64) -> bool {
        match op {
            "eq" | "=" | "==" => (actual - expected).abs() < f64::EPSILON,
            "ne" | "!=" => (actual - expected).abs() >= f64::EPSILON,
            "gt" | ">" => actual > expected,
            "gte" | ">=" => actual >= expected,
            "lt" | "<" => actual < expected,
            "lte" | "<=" => actual <= expected,
            _ => false,
        }
    }

    fn assert_tutorial_report_verifier(
        report: &serde_json::Value,
        required_fields: &[String],
        assertions: &[TutorialGuiReportAssertion],
    ) {
        for path in required_fields {
            assert!(
                tutorial_json_path(report, path).is_some(),
                "oracle report is missing required path '{path}'"
            );
        }
        for assertion in assertions {
            match assertion {
                TutorialGuiReportAssertion::Value {
                    path,
                    equals,
                    compare,
                    non_empty,
                } => {
                    let actual = tutorial_json_path(report, path).unwrap_or_else(|| {
                        panic!("oracle report is missing asserted path '{path}'")
                    });
                    if let Some(expected) = equals {
                        assert_eq!(actual, expected, "report equality failed at '{path}'");
                    }
                    if let Some(compare) = compare {
                        assert!(
                            tutorial_numeric_comparison(
                                actual.as_f64().expect("numeric report value"),
                                &compare.op,
                                compare.value.as_f64().expect("numeric expected value"),
                            ),
                            "report numeric comparison failed at '{path}'"
                        );
                    }
                    if *non_empty {
                        let populated = match actual {
                            serde_json::Value::Array(values) => !values.is_empty(),
                            serde_json::Value::Object(values) => !values.is_empty(),
                            serde_json::Value::String(value) => !value.is_empty(),
                            _ => false,
                        };
                        assert!(populated, "report value at '{path}' must be non-empty");
                    }
                }
                TutorialGuiReportAssertion::Relation {
                    left_path,
                    op,
                    right_path,
                } => {
                    let left = tutorial_json_path(report, left_path)
                        .and_then(serde_json::Value::as_f64)
                        .unwrap_or_else(|| panic!("missing numeric left path '{left_path}'"));
                    let right = tutorial_json_path(report, right_path)
                        .and_then(serde_json::Value::as_f64)
                        .unwrap_or_else(|| panic!("missing numeric right path '{right_path}'"));
                    assert!(
                        tutorial_numeric_comparison(left, op, right),
                        "report relation failed: {left_path} {op} {right_path}"
                    );
                }
            }
        }
    }

    #[test]
    fn vkorc1_pair_gui_starter_and_oracle_are_independent_and_base_bound() {
        let source: TutorialSourceUnit = serde_json::from_str(include_str!(
            "../docs/tutorial/sources/08-04_vkorc1_warfarin_promoter_luciferase_gui.json"
        ))
        .unwrap();
        let contract = source.generated_chapter.unwrap().gui_acceptance.unwrap();
        let examples = load_workflow_examples(&example_dir()).unwrap();
        let by_id = example_lookup(&examples);
        let starter_dir = TempDir::new().unwrap();
        let oracle_dir = TempDir::new().unwrap();
        let starter = run_example_workflow_for_project_state(
            &by_id[&contract.starter.example_id].example,
            Path::new("."),
            starter_dir.path(),
        )
        .unwrap();
        let oracle = run_example_workflow_for_project_state(
            &by_id[&contract.oracle.example_id].example,
            Path::new("."),
            oracle_dir.path(),
        )
        .unwrap();
        let starter = GentleEngine::from_state(starter);
        let oracle = GentleEngine::from_state(oracle);
        let input = "vkorc1_rs9923231_promoter_fragment";
        let reference = "vkorc1_rs9923231_promoter_reference";
        let alternate = "vkorc1_rs9923231_promoter_alternate";
        assert_eq!(starter.state().sequences.len(), 1);
        assert_eq!(oracle.state().sequences.len(), 3);
        assert_eq!(
            starter
                .evaluate_fact_expression(&contract.completion_condition, &[])
                .truth,
            crate::engine::protocol::FactTruth::Unsatisfied
        );
        assert_eq!(
            oracle
                .evaluate_fact_expression(&contract.completion_condition, &[])
                .truth,
            crate::engine::protocol::FactTruth::Satisfied
        );
        let source_bases = starter.state().sequences[input].forward_bytes();
        assert_eq!(source_bases, b"aaaaaacaaaaaaaaaaaaa");
        assert_eq!(
            source_bases,
            oracle.state().sequences[input].forward_bytes()
        );
        // GenBank preserves input case; materialization writes the selected base uppercase.
        let mut reference_bases = source_bases.to_vec();
        reference_bases[6] = b'C';
        assert_eq!(
            reference_bases,
            oracle.state().sequences[reference].forward_bytes()
        );
        let differences: Vec<_> = reference_bases
            .iter()
            .zip(oracle.state().sequences[alternate].forward_bytes())
            .enumerate()
            .filter(|(_, (before, after))| before != after)
            .map(|(position, (before, after))| (position, *before, *after))
            .collect();
        assert_eq!(differences, vec![(6, b'C', b'T')]);
        assert_eq!(oracle.state().sequences[alternate].len(), 20);
        assert!(contract.steps.iter().any(|step| {
            matches!(&step.interaction, TutorialGuiInteraction::ReplaceText { text } if text == "T")
        }));
        let path = oracle_dir.path().join("reopened.json");
        oracle.state().save_to_path(path.to_str().unwrap()).unwrap();
        let reopened = ProjectState::load_from_path(path.to_str().unwrap()).unwrap();
        for seq_id in [input, reference, alternate] {
            assert_eq!(
                reopened.sequences[seq_id].forward_bytes(),
                oracle.state().sequences[seq_id].forward_bytes()
            );
            assert_eq!(
                serde_json::to_value(reopened.sequences[seq_id].features()).unwrap(),
                serde_json::to_value(oracle.state().sequences[seq_id].features()).unwrap()
            );
        }
    }

    #[test]
    fn tss_gui_acceptance_starter_and_oracle_are_independent_and_report_bound() {
        let source: TutorialSourceUnit = serde_json::from_str(include_str!(
            "../docs/tutorial/sources/08-15_tss_collection_gui.json"
        ))
        .unwrap();
        let contract = source.generated_chapter.unwrap().gui_acceptance.unwrap();
        let examples = load_workflow_examples(&example_dir()).unwrap();
        let by_id = example_lookup(&examples);
        let starter_dir = TempDir::new().unwrap();
        let oracle_dir = TempDir::new().unwrap();
        let starter = run_example_workflow_for_project_state(
            &by_id[&contract.starter.example_id].example,
            Path::new("."),
            starter_dir.path(),
        )
        .unwrap();
        let oracle = run_example_workflow_for_project_state(
            &by_id[&contract.oracle.example_id].example,
            Path::new("."),
            oracle_dir.path(),
        )
        .unwrap();
        let starter = GentleEngine::from_state(starter);
        let mut oracle = GentleEngine::from_state(oracle);
        assert_eq!(starter.state().sequences.len(), 1);
        assert_eq!(oracle.state().sequences.len(), 4);
        assert_eq!(
            starter
                .evaluate_fact_expression(&contract.completion_condition, &[])
                .truth,
            crate::engine::protocol::FactTruth::Unsatisfied
        );
        assert_eq!(
            oracle
                .evaluate_fact_expression(&contract.completion_condition, &[])
                .truth,
            crate::engine::protocol::FactTruth::Satisfied
        );
        let report = oracle.get_tss_collection("tss_windows").unwrap();
        let json = serde_json::to_value(&report).unwrap();
        for step in &contract.steps {
            for verifier in &step.verifiers {
                if let TutorialGuiVerifier::Report {
                    schema,
                    required_fields,
                    assertions,
                    ..
                } = verifier
                {
                    assert_eq!(schema, "gentle.tss_collection.v1");
                    assert_tutorial_report_verifier(&json, required_fields, assertions);
                } else if let TutorialGuiVerifier::State { seq_ids, .. }
                | TutorialGuiVerifier::DnaWindows { seq_ids } = verifier
                {
                    for seq_id in seq_ids {
                        assert!(
                            oracle.state().sequences.contains_key(seq_id),
                            "TSS tutorial state verifier references missing oracle sequence {seq_id}"
                        );
                    }
                }
            }
        }
        let path = oracle_dir.path().join("reopened.json");
        oracle.state().save_to_path(path.to_str().unwrap()).unwrap();
        let state = ProjectState::load_from_path(path.to_str().unwrap()).unwrap();
        let reopened = GentleEngine::from_state(state);
        assert_eq!(
            serde_json::to_value(reopened.get_tss_collection("tss_windows").unwrap()).unwrap(),
            json
        );
        // Registry recovery remains contributor coverage even though the
        // learner tutorial no longer includes Forget/Undo interaction steps.
        let intact = serde_json::to_value(oracle.state()).unwrap();
        oracle
            .apply(Operation::ForgetTssCollection {
                collection_id: "tss_windows".into(),
            })
            .unwrap();
        assert_eq!(
            oracle
                .evaluate_fact_expression(&contract.completion_condition, &[])
                .truth,
            crate::engine::protocol::FactTruth::Unsatisfied,
            "forget must remove the collection from the registry"
        );
        assert_eq!(
            serde_json::to_value(&oracle.state().sequences).unwrap(),
            intact["sequences"]
        );
        oracle.undo_last_operation().unwrap();
        assert_eq!(serde_json::to_value(oracle.state()).unwrap(), intact);
        assert_eq!(
            oracle
                .evaluate_fact_expression(&contract.completion_condition, &[])
                .truth,
            crate::engine::protocol::FactTruth::Satisfied,
            "undo must restore the collection's completion fact"
        );
        let member = &report.members[0].tss.output_seq_id;
        oracle
            .state_mut()
            .sequences
            .get_mut(member)
            .unwrap()
            .features_mut()
            .clear();
        assert!(
            oracle
                .get_tss_collection("tss_windows")
                .unwrap_err()
                .message
                .contains("edited")
        );
        let before = serde_json::to_value(oracle.state()).unwrap();
        oracle
            .apply(Operation::ForgetTssCollection {
                collection_id: "tss_windows".into(),
            })
            .unwrap();
        assert!(
            oracle
                .list_tss_collections()
                .unwrap()
                .collections
                .is_empty()
        );
        assert_eq!(oracle.state().sequences.len(), 4);
        oracle.undo_last_operation().unwrap();
        assert_eq!(serde_json::to_value(oracle.state()).unwrap(), before);
        assert!(
            oracle.get_tss_collection("tss_windows").is_err(),
            "undo restores registry metadata, not stale biological content"
        );
    }

    #[test]
    fn simple_pcr_gui_acceptance_starter_and_oracle_bound_completion_fact() {
        let manifest =
            load_tutorial_manifest(&tutorial_manifest_path()).expect("load tutorial manifest");
        let chapter = manifest
            .chapters
            .iter()
            .find(|chapter| chapter.id == "simple_pcr_selection_gui")
            .expect("simple PCR GUI tutorial chapter");
        let acceptance = chapter
            .gui_acceptance
            .as_ref()
            .expect("simple PCR GUI acceptance contract");
        let opening_step = acceptance.steps.first().expect("opening GUI step");
        assert_eq!(
            opening_step.window,
            crate::tutorial_gui_semantics::WINDOW_MAIN
        );
        assert_eq!(
            opening_step.target,
            crate::tutorial_gui_semantics::MAIN_PROJECT_SEQUENCE_OPEN
        );
        assert!(matches!(
            opening_step.interaction,
            TutorialGuiInteraction::DoubleClick
        ));
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let by_id = example_lookup(&examples);

        let starter_dir = TempDir::new().expect("starter run dir");
        let starter = run_example_workflow_for_project_state(
            &by_id
                .get(acceptance.starter.example_id.as_str())
                .expect("starter workflow")
                .example,
            Path::new("."),
            starter_dir.path(),
        )
        .expect("run starter workflow");
        let compact_template = starter.sequences.get("tp73_locus").expect("compact TP73");
        assert_eq!(
            compact_template.len(),
            800,
            "GUI smoke must not design on the full locus"
        );
        let compact_bases = compact_template.forward_bytes().to_vec();
        let full_source = starter
            .sequences
            .get("simple_pcr_source_locus")
            .expect("TP73 source");
        assert_eq!(compact_bases, full_source.forward_bytes()[61520..62320]);
        assert_eq!(
            acceptance
                .oracle
                .seq_id_map
                .get("tp73_locus")
                .map(String::as_str),
            Some("simple_pcr_template"),
        );
        assert!(acceptance.steps.iter().any(|step| matches!(
            &step.interaction,
            TutorialGuiInteraction::ReplaceText { text } if text == "=200 .. 600"
        )));
        let starter_sequence_ids = starter.sequences.keys().cloned().collect::<HashSet<_>>();
        let starter_engine = GentleEngine::from_state(starter);
        assert_eq!(
            starter_engine
                .evaluate_fact_expression(&acceptance.completion_condition, &[])
                .truth,
            crate::engine::protocol::FactTruth::Unsatisfied,
            "the GUI starter must not already satisfy the tutorial completion condition"
        );
        for step in acceptance
            .steps
            .iter()
            .filter(|step| step.scientific_effect)
        {
            let truth = starter_engine
                .evaluate_fact_expression(step.before.as_ref().expect("validated before"), &[])
                .truth;
            if step.allow_preexisting {
                assert_ne!(
                    truth,
                    crate::engine::protocol::FactTruth::Unknown,
                    "scientific-effect step '{}' may allow pre-existing state but not unknown readiness",
                    step.id
                );
            } else {
                assert_eq!(
                    truth,
                    crate::engine::protocol::FactTruth::Unsatisfied,
                    "scientific-effect step '{}' must have an unsatisfied starter precondition",
                    step.id
                );
            }
        }

        let oracle_dir = TempDir::new().expect("oracle run dir");
        let oracle = run_example_workflow_for_project_state(
            &by_id
                .get(acceptance.oracle.example_id.as_str())
                .expect("oracle workflow")
                .example,
            Path::new("."),
            oracle_dir.path(),
        )
        .expect("run oracle workflow");
        assert_eq!(
            compact_bases,
            oracle
                .sequences
                .get("simple_pcr_template")
                .expect("oracle template")
                .forward_bytes(),
            "GUI and oracle must design on identical compact TP73 sequence content",
        );
        let oracle_sequence_ids = oracle.sequences.keys().cloned().collect::<HashSet<_>>();
        for (starter_seq_id, oracle_seq_id) in &acceptance.oracle.seq_id_map {
            assert!(
                starter_sequence_ids.contains(starter_seq_id),
                "seq_id_map source '{starter_seq_id}' must exist in starter state"
            );
            assert!(
                oracle_sequence_ids.contains(oracle_seq_id),
                "seq_id_map target '{oracle_seq_id}' must exist in oracle state"
            );
        }
        let oracle_engine = GentleEngine::from_state(oracle);
        assert_eq!(
            oracle_engine
                .evaluate_fact_expression(&acceptance.completion_condition, &[])
                .truth,
            crate::engine::protocol::FactTruth::Satisfied,
            "the oracle must satisfy the tutorial completion condition"
        );
        for step in acceptance
            .steps
            .iter()
            .filter(|step| step.scientific_effect)
        {
            assert_eq!(
                oracle_engine
                    .evaluate_fact_expression(step.after.as_ref().expect("validated after"), &[])
                    .truth,
                crate::engine::protocol::FactTruth::Satisfied,
                "scientific-effect step '{}' must have a satisfied oracle postcondition",
                step.id
            );
            for verifier in &step.verifiers {
                if let TutorialGuiVerifier::Report {
                    report_id,
                    schema,
                    required_fields,
                    assertions,
                } = verifier
                {
                    let report = oracle_engine
                        .get_primer_design_report(report_id)
                        .expect("oracle primer-design report");
                    assert_eq!(report.schema, *schema);
                    let report = serde_json::to_value(report).expect("serialize oracle report");
                    assert_tutorial_report_verifier(&report, required_fields, assertions);
                }
            }
        }
    }

    #[test]
    fn cloning_gui_acceptance_starters_do_not_presatisfy_oracles() {
        let manifest = load_tutorial_manifest(&tutorial_manifest_path()).expect("manifest");
        let examples = load_workflow_examples(&example_dir()).expect("examples");
        let by_id = example_lookup(&examples);
        for id in [
            "load_branch_reverse_complement_pgex_fasta",
            "load_and_digest_pgex",
        ] {
            let acceptance = manifest
                .chapters
                .iter()
                .find(|c| c.id == id)
                .and_then(|c| c.gui_acceptance.as_ref())
                .expect("cloning acceptance");
            let starter_dir = TempDir::new().expect("starter");
            let oracle_dir = TempDir::new().expect("oracle");
            let run = |id: &str, path: &Path| {
                GentleEngine::from_state(
                    run_example_workflow_for_project_state(
                        &by_id[id].example,
                        Path::new("."),
                        path,
                    )
                    .expect("workflow"),
                )
            };
            let starter = run(&acceptance.starter.example_id, starter_dir.path());
            let oracle = run(&acceptance.oracle.example_id, oracle_dir.path());
            assert_eq!(
                starter
                    .evaluate_fact_expression(&acceptance.completion_condition, &[])
                    .truth,
                crate::engine::protocol::FactTruth::Unsatisfied,
                "{id}"
            );
            assert_eq!(
                oracle
                    .evaluate_fact_expression(&acceptance.completion_condition, &[])
                    .truth,
                crate::engine::protocol::FactTruth::Satisfied,
                "{id}"
            );
            for step in acceptance.steps.iter().filter(|s| s.scientific_effect) {
                assert_eq!(
                    starter
                        .evaluate_fact_expression(step.before.as_ref().expect("before"), &[])
                        .truth,
                    crate::engine::protocol::FactTruth::Unsatisfied
                );
                assert_eq!(
                    oracle
                        .evaluate_fact_expression(step.after.as_ref().expect("after"), &[])
                        .truth,
                    crate::engine::protocol::FactTruth::Satisfied
                );
                assert!(step.verifiers.iter().any(|v| matches!(v,
                    TutorialGuiVerifier::State { seq_ids, compare_with_oracle: true } if !seq_ids.is_empty())));
            }
        }
    }

    #[test]
    fn tutorial_catalog_parses_and_paths_exist() {
        let catalog =
            load_tutorial_catalog(&tutorial_catalog_path()).expect("load tutorial catalog");
        assert!(
            !catalog.entries.is_empty(),
            "Expected at least one tutorial catalog entry"
        );
        for entry in &catalog.entries {
            let path = PathBuf::from(&entry.path);
            assert!(
                path.exists(),
                "tutorial catalog entry '{}' points to missing path '{}'",
                entry.id,
                display_path(&path)
            );
            assert!(
                entry.review_status.as_deref().is_some(),
                "tutorial catalog entry '{}' should surface review status",
                entry.id
            );
        }
        let generated_manifest = PathBuf::from(&catalog.generated_runtime.manifest_path);
        assert!(
            generated_manifest.exists(),
            "catalog manifest path should exist: '{}'",
            display_path(&generated_manifest)
        );
    }

    #[test]
    fn tutorial_catalog_navigation_is_bounded_and_resolves_ids() {
        let catalog =
            load_tutorial_catalog(&tutorial_catalog_path()).expect("load tutorial catalog");
        let by_id = catalog
            .entries
            .iter()
            .map(|entry| (entry.id.as_str(), entry))
            .collect::<HashMap<_, _>>();

        let tss_collection = by_id
            .get("tss_collection_gui")
            .expect("TSS collection tutorial");
        assert_eq!(
            tss_collection.prerequisites,
            ["motif_logo_to_promoter_trace"]
        );
        assert_eq!(tss_collection.next_steps, ["tss_regulatory_view_gui"]);

        let generated_prerequisite = by_id
            .get("gibson_specialist_testing_baseline")
            .expect("generated Gibson baseline");
        assert_eq!(
            generated_prerequisite.prerequisites,
            ["gibson_two_fragment_overlap_preview"]
        );
        assert_eq!(
            generated_prerequisite.next_steps,
            ["gibson_specialist_testing_gui"]
        );

        let known_ids = by_id.keys().map(|id| (*id).to_string()).collect();
        let mut invalid = catalog.entries.clone();
        invalid[0].next_steps = vec!["missing_tutorial".to_string()];
        let error = validate_tutorial_catalog_navigation(&invalid, &known_ids)
            .expect_err("unknown navigation target should fail");
        assert!(error.contains("missing_tutorial"), "{error}");
    }

    #[test]
    fn tutorial_catalog_navigation_load_rejects_invalid_links_in_both_directions() {
        let catalog = load_tutorial_catalog(&tutorial_catalog_path()).unwrap();
        let base = serde_json::to_value(&catalog).unwrap();
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("catalog.json");
        let other = &catalog.entries[1].id;
        for field in ["prerequisites", "next_steps"] {
            for (targets, expected) in [
                (vec![String::new()], "blank"),
                (vec!["   ".to_string()], "blank"),
                (vec![other.clone(), other.clone()], "repeats"),
                (vec![catalog.entries[0].id.clone()], "itself"),
                (vec!["missing_tutorial".to_string()], "unknown"),
                (
                    catalog.entries[1..5].iter().map(|e| e.id.clone()).collect(),
                    "maximum 3",
                ),
            ] {
                let mut value = base.clone();
                value["entries"][0][field] = serde_json::json!(targets);
                fs::write(&path, serde_json::to_vec(&value).unwrap()).unwrap();
                let error = load_tutorial_catalog(&path).unwrap_err();
                assert!(error.contains("navigation validation error"), "{error}");
                assert!(error.contains(field), "{error}");
                assert!(error.contains(expected), "{error}");
            }
            let mut value = base.clone();
            value["entries"][0][field] = serde_json::json!(
                catalog.entries[1..4]
                    .iter()
                    .map(|e| &e.id)
                    .collect::<Vec<_>>()
            );
            fs::write(&path, serde_json::to_vec(&value).unwrap()).unwrap();
            assert!(
                load_tutorial_catalog(&path).is_ok(),
                "three {field} allowed"
            );
        }
    }

    #[test]
    fn tutorial_catalog_without_navigation_still_loads() {
        let mut value =
            serde_json::to_value(load_tutorial_catalog(&tutorial_catalog_path()).unwrap()).unwrap();
        for entry in value["entries"].as_array_mut().unwrap() {
            let entry = entry.as_object_mut().unwrap();
            entry.remove("prerequisites");
            entry.remove("next_steps");
        }
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("catalog.json");
        fs::write(&path, serde_json::to_vec(&value).unwrap()).unwrap();
        let catalog = load_tutorial_catalog(&path).unwrap();
        assert!(
            catalog
                .entries
                .iter()
                .all(|entry| { entry.prerequisites.is_empty() && entry.next_steps.is_empty() })
        );
    }

    #[test]
    fn tss_tutorial_agent_drafts_parse_and_keep_mutations_reviewed() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR"));
        let units = load_tutorial_source_units(&root.join(DEFAULT_TUTORIAL_SOURCE_DIR))
            .expect("load tutorial sources");
        let check = check_tutorial_agent_parity(&units, root);
        assert!(check.findings.is_empty(), "{:?}", check.findings);
        assert_eq!(check.summary.tutorials, 5);
        assert_eq!(check.summary.cases, 27);
        assert_eq!(check.summary.declared_mutating, 8);
        // The 06.07 preview writes a report, so parser approval includes it
        // without changing the author's biological/project mutation count.
        assert_eq!(check.summary.parser_state_mutating, 16);

        let mut sequence_design = units
            .iter()
            .find(|unit| unit.id == "synthetic_sequence_design")
            .expect("sequence-design tutorial")
            .clone();
        let preview = sequence_design
            .agent_parity
            .as_mut()
            .expect("sequence-design agent contract")
            .cases
            .iter_mut()
            .find(|case| case.id == "preview_joint_constraints")
            .expect("report-writing preview");
        assert_eq!(preview.execution, TutorialAgentExecutionIntent::Ask);
        assert!(!preview.mutating);
        preview.execution = TutorialAgentExecutionIntent::Auto;
        let blocked = check_tutorial_agent_parity(&[sequence_design], root);
        assert_eq!(blocked.summary.parser_state_mutating, 1);
        assert_eq!(blocked.findings.len(), 1, "{:?}", blocked.findings);
        assert_eq!(blocked.findings[0].code, "auto_blocked_by_runtime");
        assert_eq!(blocked.findings[0].tutorial_id, "synthetic_sequence_design");
        assert_eq!(blocked.findings[0].case_id, "preview_joint_constraints");
    }

    #[test]
    fn tutorial_source_units_generate_committed_catalog() {
        let generated = generate_tutorial_catalog_from_sources(
            &tutorial_catalog_meta_path(),
            &tutorial_source_dir(),
        )
        .expect("generate tutorial catalog from sources");
        let committed = load_tutorial_catalog(&tutorial_catalog_path())
            .expect("load committed tutorial catalog");
        let generated_json =
            serde_json::to_string_pretty(&generated).expect("serialize generated tutorial catalog");
        let committed_json =
            serde_json::to_string_pretty(&committed).expect("serialize committed tutorial catalog");
        assert_eq!(
            generated_json, committed_json,
            "committed tutorial catalog should match generated source units"
        );
    }

    #[test]
    fn tutorial_sources_are_v4_with_catalog_group_assignments() {
        let sources =
            load_tutorial_source_units(&tutorial_source_dir()).expect("load tutorial sources");
        assert!(
            !sources.is_empty(),
            "Expected at least one tutorial source unit"
        );
        let unnumbered_reference_units = HashSet::from([
            "generated_hub".to_string(),
            "tutorial_landscape_overview".to_string(),
        ]);
        for source in &sources {
            assert_eq!(
                source.schema, TUTORIAL_SOURCE_SCHEMA,
                "source '{}' should be migrated to the current tutorial source schema",
                source.id
            );
            let catalog = source
                .catalog
                .as_ref()
                .unwrap_or_else(|| panic!("source '{}' should define a catalog entry", source.id));
            assert!(
                catalog.group.is_some(),
                "source '{}' should define catalog.group",
                source.id
            );
            if unnumbered_reference_units.contains(&source.id) {
                assert!(
                    catalog.group_position.is_none(),
                    "reference source '{}' should be grouped but unnumbered",
                    source.id
                );
            } else {
                assert!(
                    catalog.group_position.is_some(),
                    "tutorial source '{}' should define catalog.group_position",
                    source.id
                );
            }
        }
    }

    #[test]
    fn tutorial_catalog_meta_defines_decimal_group_taxonomy() {
        let meta =
            load_tutorial_catalog_meta(&tutorial_catalog_meta_path()).expect("load catalog meta");
        assert_eq!(meta.schema, TUTORIAL_CATALOG_META_SCHEMA);
        let group_codes = meta
            .groups
            .iter()
            .map(|group| group.code.as_str())
            .collect::<Vec<_>>();
        assert_eq!(
            group_codes,
            [
                "01", "02", "03", "04", "05", "06", "07", "08", "09", "10", "11"
            ]
        );
        assert_eq!(meta.groups[10].label, "DNA Nanotechnology");
    }

    #[test]
    fn tutorial_catalog_entries_have_group_and_decimal_placement() {
        let catalog =
            load_tutorial_catalog(&tutorial_catalog_path()).expect("load tutorial catalog");
        let source_count = load_tutorial_source_units(&tutorial_source_dir())
            .expect("load tutorial sources")
            .len();
        assert_eq!(
            catalog.entries.len(),
            source_count,
            "committed tutorial catalog should cover every source unit"
        );
        let unnumbered_reference_units = HashSet::from([
            "generated_hub".to_string(),
            "tutorial_landscape_overview".to_string(),
        ]);
        for entry in &catalog.entries {
            assert!(
                entry.group.is_some(),
                "catalog entry '{}' should include a tutorial group",
                entry.id
            );
            if unnumbered_reference_units.contains(&entry.id) {
                assert!(
                    entry.decimal_id.is_none(),
                    "reference catalog entry '{}' should not have a decimal id",
                    entry.id
                );
            } else {
                assert!(
                    entry.group_position.is_some(),
                    "catalog entry '{}' should include a position within its group",
                    entry.id
                );
                assert!(
                    entry.decimal_id.is_some(),
                    "catalog entry '{}' should include a derived decimal id",
                    entry.id
                );
            }
        }
    }

    #[test]
    fn tutorial_dual_surface_units_are_one_source_unit() {
        let sources =
            load_tutorial_source_units(&tutorial_source_dir()).expect("load tutorial sources");
        for id in [
            "simple_pcr_selection_gui",
            "tp73_uniprot_projection_audit_cli",
        ] {
            let unit = sources
                .iter()
                .find(|unit| unit.id == id)
                .unwrap_or_else(|| panic!("missing source unit '{id}'"));
            assert!(
                unit.catalog.is_some(),
                "dual-surface source unit '{id}' should define a catalog entry"
            );
            assert!(
                unit.generated_chapter.is_some(),
                "dual-surface source unit '{id}' should define a generated chapter"
            );
        }
    }

    #[test]
    fn tutorial_catalog_check_passes_on_committed_tree() {
        check_tutorial_catalog_generated(
            &tutorial_catalog_meta_path(),
            &tutorial_source_dir(),
            &tutorial_catalog_path(),
        )
        .expect("committed tutorial catalog should match source units");
    }

    #[test]
    fn tutorial_source_units_generate_committed_manifest() {
        let generated = generate_tutorial_manifest_from_sources(
            &tutorial_catalog_meta_path(),
            &tutorial_source_dir(),
        )
        .expect("generate tutorial manifest from sources");
        let committed = load_tutorial_manifest(&tutorial_manifest_path())
            .expect("load committed tutorial manifest");
        let generated_json = serde_json::to_string_pretty(&generated)
            .expect("serialize generated tutorial manifest");
        let committed_json = serde_json::to_string_pretty(&committed)
            .expect("serialize committed tutorial manifest");
        assert_eq!(
            generated_json, committed_json,
            "committed tutorial manifest should match generated source units"
        );
    }

    #[test]
    fn tutorial_manifest_check_passes_on_committed_tree() {
        check_tutorial_manifest_generated(
            &tutorial_catalog_meta_path(),
            &tutorial_source_dir(),
            &tutorial_manifest_path(),
        )
        .expect("committed tutorial manifest should match source units");
    }

    #[test]
    fn tutorial_review_manifest_stale_date_warns() {
        let dir = TempDir::new().expect("temp tutorial dir");
        let tutorial_dir = dir.path().join("docs/tutorial");
        let manifest_path = tutorial_dir.join("manifest.json");
        let review_path = tutorial_dir.join("review_manifest.json");
        let workflow_path = dir
            .path()
            .join(DEFAULT_WORKFLOW_EXAMPLE_DIR)
            .join("minimal_example.json");
        fs::create_dir_all(&tutorial_dir).unwrap();
        fs::create_dir_all(workflow_path.parent().unwrap()).unwrap();
        fs::write(&workflow_path, b"{}\n").unwrap();
        let manifest = TutorialManifest {
            schema: TUTORIAL_MANIFEST_SCHEMA.to_string(),
            description: "test manifest".to_string(),
            concepts: vec![TutorialConcept {
                id: "concept".to_string(),
                name: "Concept".to_string(),
                description: String::new(),
            }],
            chapters: vec![minimal_tutorial_chapter("stale_review")],
        };
        fs::write(
            &review_path,
            r#"{
  "schema": "gentle.tutorial_review_manifest.v1",
  "warn_after_months": 12,
  "entries": [
    {
      "tutorial_id": "stale_review",
      "tutorial_kind": "generated_chapter",
      "tutorial_status": "active",
      "replaced_by": null,
      "codex_reviewed_at": null,
      "human_reviewed_at": "2024-01-01",
      "human_reviewer": "smoe"
    }
  ]
}
"#,
        )
        .expect("write review manifest");
        commit_synthetic_review_history(dir.path(), "2023-12-31T00:00:00Z");

        let context =
            tutorial_review_context_for_date(&manifest_path, &manifest, Some((2026, 5, 21)))
                .expect("review context");

        assert!(
            context
                .warnings
                .iter()
                .any(|warning| warning.contains("older than 12 months")),
            "expected stale review warning, got {:?}",
            context.warnings
        );
    }

    #[test]
    fn tutorial_review_dependency_staleness_marks_source_changes() {
        let dir = TempDir::new().expect("temp tutorial dir");
        let repo_root = dir.path();
        let tutorial_dir = repo_root.join("docs/tutorial");
        let source_dir = tutorial_dir.join("sources");
        let manifest_path = tutorial_dir.join("manifest.json");
        let review_path = tutorial_dir.join("review_manifest.json");
        fs::create_dir_all(&source_dir).expect("create source dir");
        fs::create_dir_all(repo_root.join("docs/examples/workflows")).expect("create workflow dir");
        fs::write(
            source_dir.join("01_stale_dependency.json"),
            r#"{
  "schema": "gentle.tutorial_source.v4",
  "id": "stale_dependency",
  "title": "Stale Dependency",
  "group": "01",
  "group_position": 1,
  "catalog": {
    "order": 1,
    "path": "docs/tutorial/stale_dependency.md",
    "group": "01",
    "group_position": 1,
    "type": "guided_walkthrough",
    "status": "manual",
    "source": "synthetic",
    "audiences": ["test"],
    "notes": "Synthetic source for dependency staleness tests."
  }
}
"#,
        )
        .expect("write source");
        fs::write(
            tutorial_dir.join("stale_dependency.md"),
            "# Stale Dependency\n",
        )
        .expect("write markdown");
        fs::write(
            &review_path,
            r#"{
  "schema": "gentle.tutorial_review_manifest.v1",
  "warn_after_months": 240,
  "entries": [
    {
      "tutorial_id": "stale_dependency",
      "tutorial_kind": "guided_walkthrough",
      "tutorial_status": "active",
      "replaced_by": null,
      "codex_reviewed_at": null,
      "human_reviewed_at": "2024-01-01",
      "human_reviewer": "smoe"
    }
  ]
}
"#,
        )
        .expect("write review manifest");
        let manifest = TutorialManifest {
            schema: TUTORIAL_MANIFEST_SCHEMA.to_string(),
            description: "test manifest".to_string(),
            concepts: vec![TutorialConcept {
                id: "concept".to_string(),
                name: "Concept".to_string(),
                description: String::new(),
            }],
            chapters: vec![],
        };

        commit_synthetic_review_history(repo_root, "2024-01-02T00:00:00Z");
        let context =
            tutorial_review_context_for_date(&manifest_path, &manifest, Some((2024, 1, 2)))
                .expect("review context");
        let reason = context
            .stale_reasons_by_id
            .get("stale_dependency")
            .expect("stale dependency reason");

        assert!(
            reason.contains("source JSON") && reason.contains("changed after human review date"),
            "expected source-json stale reason, got {reason}"
        );
        assert!(
            context
                .warnings
                .iter()
                .any(|warning| warning.contains("review is stale because source JSON")),
            "expected dependency stale warning, got {:?}",
            context.warnings
        );
    }

    #[test]
    fn generated_tutorial_markdown_is_not_a_review_freshness_dependency() {
        let repo_root = Path::new(".");
        let source_path = PathBuf::from(
            "docs/tutorial/sources/02-01_load_branch_reverse_complement_pgex_fasta.json",
        );
        let dependencies = tutorial_source_dependencies(
            "load_branch_reverse_complement_pgex_fasta",
            Some(&source_path),
            "docs/tutorial/generated/chapters/02-01_load_branch_reverse_complement_pgex_fasta.md",
            Some("load_branch_reverse_complement_pgex_fasta"),
            &[],
            repo_root,
        );

        assert!(
            dependencies
                .iter()
                .any(|dependency| dependency.label == "source JSON"),
            "source JSON should remain a freshness dependency"
        );
        assert!(
            dependencies
                .iter()
                .any(|dependency| dependency.label == "workflow JSON"),
            "workflow JSON should remain a freshness dependency"
        );
        assert!(
            dependencies
                .iter()
                .all(|dependency| dependency.label != "tutorial Markdown"),
            "generated Markdown output should not stale its own review"
        );
    }

    #[test]
    fn tutorial_catalog_projects_stale_reason_and_feedback_template() {
        let dir = TempDir::new().expect("temp tutorial dir");
        let repo_root = dir.path();
        let tutorial_dir = repo_root.join("docs/tutorial");
        let source_dir = tutorial_dir.join("sources");
        let meta_path = source_dir.join("catalog_meta.json");
        let review_path = tutorial_dir.join("review_manifest.json");
        fs::create_dir_all(&source_dir).expect("create source dir");
        fs::write(
            &meta_path,
            r#"{
  "schema": "gentle.tutorial_catalog_meta.v2",
  "description": "Synthetic tutorial catalog metadata.",
  "entry_page": "docs/tutorial/README.md",
  "generated_runtime": {
    "manifest_path": "docs/tutorial/manifest.json",
    "manifest_schema": "gentle.tutorial_manifest.v2",
    "generated_readme": "docs/tutorial/generated/README.md",
    "generation_report": "docs/tutorial/generated/report.json"
  },
  "groups": [
    { "code": "01", "label": "Getting Started", "order": 1 }
  ],
  "concepts": []
}
"#,
        )
        .expect("write catalog meta");
        fs::write(
            source_dir.join("01_stale_catalog.json"),
            r#"{
  "schema": "gentle.tutorial_source.v4",
  "id": "stale_catalog",
  "title": "Stale Catalog",
  "group": "01",
  "group_position": 1,
  "catalog": {
    "order": 1,
    "path": "docs/tutorial/stale_catalog.md",
    "group": "01",
    "group_position": 1,
    "type": "guided_walkthrough",
    "status": "manual",
    "source": "synthetic",
    "audiences": ["test"],
    "notes": "Synthetic source for stale catalog projection tests."
  }
}
"#,
        )
        .expect("write source");
        fs::write(tutorial_dir.join("stale_catalog.md"), "# Stale Catalog\n")
            .expect("write markdown");
        fs::write(
            &review_path,
            r#"{
  "schema": "gentle.tutorial_review_manifest.v1",
  "warn_after_months": 240,
  "entries": [
    {
      "tutorial_id": "stale_catalog",
      "tutorial_kind": "guided_walkthrough",
      "tutorial_status": "active",
      "replaced_by": null,
      "codex_reviewed_at": null,
      "human_reviewed_at": "2024-01-01",
      "human_reviewer": "smoe"
    }
  ]
}
"#,
        )
        .expect("write review manifest");

        commit_synthetic_review_history(repo_root, "2024-01-02T00:00:00Z");
        let catalog = generate_tutorial_catalog_from_sources(&meta_path, &source_dir)
            .expect("generate tutorial catalog");
        let entry = catalog
            .entries
            .iter()
            .find(|entry| entry.id == "stale_catalog")
            .expect("catalog entry");

        assert!(entry.review_stale, "expected stale review projection");
        assert!(
            entry
                .review_stale_reason
                .as_deref()
                .is_some_and(|reason| reason.contains("source JSON")),
            "expected source JSON stale reason, got {:?}",
            entry.review_stale_reason
        );
        assert_eq!(
            entry.review_issue_template_path.as_deref(),
            Some(TUTORIAL_CONFUSION_ISSUE_TEMPLATE_PATH)
        );

        let mut review: Value = serde_json::from_slice(&fs::read(&review_path).unwrap()).unwrap();
        review["warn_after_months"] = Value::from(12);
        review["entries"][0]["human_reviewed_at"] = Value::from("2024-01-02");
        fs::write(&review_path, serde_json::to_vec(&review).unwrap()).unwrap();
        commit_synthetic_review_history(repo_root, "2024-01-02T01:00:00Z");
        let catalog = generate_tutorial_catalog_from_sources(&meta_path, &source_dir).unwrap();
        let entry = catalog
            .entries
            .iter()
            .find(|entry| entry.id == "stale_catalog")
            .unwrap();
        assert!(
            !entry.review_stale,
            "catalog age uses the revision date, not wall time"
        );
    }

    #[test]
    fn tutorial_catalog_projects_graphic_metadata_and_missing_graphic_staleness() {
        let dir = TempDir::new().expect("temp tutorial dir");
        let repo_root = dir.path();
        let tutorial_dir = repo_root.join("docs/tutorial");
        let source_dir = tutorial_dir.join("sources");
        let meta_path = source_dir.join("catalog_meta.json");
        let review_path = tutorial_dir.join("review_manifest.json");
        fs::create_dir_all(&source_dir).expect("create source dir");
        fs::write(
            &meta_path,
            r#"{
  "schema": "gentle.tutorial_catalog_meta.v2",
  "description": "Synthetic tutorial catalog metadata.",
  "entry_page": "docs/tutorial/README.md",
  "generated_runtime": {
    "manifest_path": "docs/tutorial/manifest.json",
    "manifest_schema": "gentle.tutorial_manifest.v2",
    "generated_readme": "docs/tutorial/generated/README.md",
    "generation_report": "docs/tutorial/generated/report.json"
  },
  "groups": [
    { "code": "01", "label": "Getting Started", "order": 1 }
  ],
  "concepts": []
}
"#,
        )
        .expect("write catalog meta");
        fs::write(
            source_dir.join("01_missing_graphic.json"),
            r#"{
  "schema": "gentle.tutorial_source.v4",
  "id": "missing_graphic",
  "title": "Missing Graphic",
  "group": "01",
  "group_position": 1,
  "graphics": [
    {
      "kind": "screenshot",
      "path": "docs/screenshots/missing.png",
      "caption": "Missing tutorial screenshot.",
      "illustrates_step": 1,
      "capture_date": "2026-03-20"
    }
  ],
  "catalog": {
    "order": 1,
    "path": "docs/tutorial/missing_graphic.md",
    "group": "01",
    "group_position": 1,
    "type": "guided_walkthrough",
    "status": "manual",
    "source": "synthetic",
    "audiences": ["test"],
    "notes": "Synthetic source for graphic metadata tests."
  }
}
"#,
        )
        .expect("write source");
        fs::write(
            tutorial_dir.join("missing_graphic.md"),
            "# Missing Graphic\n",
        )
        .expect("write markdown");
        fs::write(
            &review_path,
            r#"{
  "schema": "gentle.tutorial_review_manifest.v1",
  "warn_after_months": 240,
  "entries": [
    {
      "tutorial_id": "missing_graphic",
      "tutorial_kind": "guided_walkthrough",
      "tutorial_status": "active",
      "replaced_by": null,
      "codex_reviewed_at": null,
      "human_reviewed_at": "2026-03-21",
      "human_reviewer": "smoe"
    }
  ]
}
"#,
        )
        .expect("write review manifest");

        commit_synthetic_review_history(repo_root, "2026-03-22T00:00:00Z");
        let catalog = generate_tutorial_catalog_from_sources(&meta_path, &source_dir)
            .expect("generate tutorial catalog");
        let entry = catalog
            .entries
            .iter()
            .find(|entry| entry.id == "missing_graphic")
            .expect("catalog entry");

        assert_eq!(entry.graphics.len(), 1);
        assert!(
            entry.review_stale,
            "missing graphic should stale the review"
        );
        assert!(
            entry
                .review_stale_reason
                .as_deref()
                .is_some_and(|reason| reason.contains("declared graphic")),
            "expected declared-graphic stale reason, got {:?}",
            entry.review_stale_reason
        );
        assert_eq!(
            entry.review_issue_template_path.as_deref(),
            Some(TUTORIAL_ARTIFACT_ISSUE_TEMPLATE_PATH)
        );
    }

    #[test]
    fn tutorial_review_manifest_missing_entry_warns() {
        let dir = TempDir::new().expect("temp tutorial dir");
        let manifest_path = dir.path().join("manifest.json");
        let review_path = dir.path().join("review_manifest.json");
        let manifest = TutorialManifest {
            schema: TUTORIAL_MANIFEST_SCHEMA.to_string(),
            description: "test manifest".to_string(),
            concepts: vec![TutorialConcept {
                id: "concept".to_string(),
                name: "Concept".to_string(),
                description: String::new(),
            }],
            chapters: vec![minimal_tutorial_chapter("missing_review")],
        };
        fs::write(
            &review_path,
            r#"{
  "schema": "gentle.tutorial_review_manifest.v1",
  "warn_after_months": 12,
  "entries": []
}
"#,
        )
        .expect("write review manifest");

        let context =
            tutorial_review_context_for_date(&manifest_path, &manifest, Some((2026, 5, 21)))
                .expect("review context");

        assert!(
            context
                .warnings
                .iter()
                .any(|warning| warning.contains("missing entry for tutorial id 'missing_review'")),
            "expected missing-entry warning, got {:?}",
            context.warnings
        );
    }

    #[test]
    fn deprecated_tutorial_execution_failure_is_nonfatal() {
        let dir = TempDir::new().expect("temp tutorial dir");
        let examples_dir = dir.path().join("examples");
        let tutorial_dir = dir.path().join("tutorial");
        let output_dir = tutorial_dir.join("generated");
        fs::create_dir_all(&examples_dir).expect("create examples dir");
        fs::create_dir_all(&tutorial_dir).expect("create tutorial dir");
        fs::write(
            examples_dir.join("deprecated_example.json"),
            r#"{
  "schema": "gentle.workflow_example.v1",
  "id": "deprecated_example",
  "title": "Deprecated Example",
  "summary": "Synthetic deprecated tutorial example.",
  "test_mode": "always",
  "required_files": [],
  "tags": [],
  "workflow": {
    "run_id": "deprecated_example",
    "ops": [
      {
        "LoadFile": {
          "path": "missing-input.fa",
          "as_id": "missing_input"
        }
      }
    ]
  }
}
"#,
        )
        .expect("write workflow example");
        fs::write(
            tutorial_dir.join("manifest.json"),
            r#"{
  "schema": "gentle.tutorial_manifest.v1",
  "description": "Synthetic tutorial manifest.",
  "concepts": [
    {
      "id": "concept",
      "name": "Concept",
      "description": "Synthetic concept."
    }
  ],
  "chapters": [
    {
      "id": "deprecated_tutorial",
      "order": 1,
      "title": "Deprecated Tutorial",
      "example_id": "deprecated_example",
      "tier": "core",
      "guide_path": null,
      "summary": "Synthetic deprecated tutorial.",
      "narrative": "Synthetic narrative.",
      "use_cases": ["Test deprecated review handling."],
      "gui_steps": ["Open the synthetic tutorial."],
      "cli_steps": [],
      "step_expectations": [],
      "prerequisites": [],
      "local_execution_note": null,
      "learning_objectives": ["Understand deprecated tutorial handling."],
      "concepts": ["concept"],
      "parameter_notes": [],
      "follow_up_commands": [],
      "retain_outputs": [],
      "checkpoints": []
    }
  ]
}
"#,
        )
        .expect("write tutorial manifest");
        fs::write(
            tutorial_dir.join("review_manifest.json"),
            r#"{
  "schema": "gentle.tutorial_review_manifest.v1",
  "warn_after_months": 12,
  "entries": [
    {
      "tutorial_id": "deprecated_tutorial",
      "tutorial_kind": "generated_chapter",
      "tutorial_status": "deprecated",
      "replaced_by": null,
      "codex_reviewed_at": null,
      "human_reviewed_at": null,
      "human_reviewer": null
    }
  ]
}
"#,
        )
        .expect("write review manifest");

        let report = generate_tutorial_docs(
            &examples_dir,
            &tutorial_dir.join("manifest.json"),
            &output_dir,
            Path::new("."),
        )
        .expect("deprecated tutorial execution failure should warn, not fail");

        assert!(
            report
                .warnings
                .iter()
                .any(|warning| warning
                    .contains("did not block generation despite execution failure")),
            "expected deprecated execution warning, got {:?}",
            report.warnings
        );
    }

    #[test]
    fn tutorial_core_chapters_map_to_always_examples() {
        let manifest =
            load_tutorial_manifest(&tutorial_manifest_path()).expect("load tutorial manifest");
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let by_id = example_lookup(&examples);
        let mut core_count = 0usize;
        for chapter in &manifest.chapters {
            if chapter.tier != TutorialTier::Core {
                continue;
            }
            core_count += 1;
            let loaded = by_id
                .get(&chapter.example_id)
                .expect("core chapter example should exist");
            assert_eq!(
                loaded.example.test_mode,
                ExampleTestMode::Always,
                "core chapter '{}' should map to always-mode example",
                chapter.id
            );
        }
        assert!(
            core_count > 0,
            "Expected at least one core tutorial chapter"
        );
    }

    #[test]
    fn tutorial_generate_is_deterministic() {
        let _blast_tools = tutorial_blast_tools();
        let _serial = lock_jaspar_registry_for_test();
        crate::tf_motifs::reload_builtin_for_test();
        let source = example_dir();
        let manifest = tutorial_manifest_path();
        let repo_root = Path::new(".");
        let first_dir = TempDir::new().expect("create first temp dir");
        let second_dir = TempDir::new().expect("create second temp dir");
        let first_out = first_dir.path().join("generated");
        let second_out = second_dir.path().join("generated");
        let report = generate_tutorial_docs(&source, &manifest, &first_out, repo_root)
            .expect("first generation should pass");
        assert!(
            !report
                .chapters
                .iter()
                .find(|chapter| { chapter.id == "region_homology_promoter_modules_offline" })
                .unwrap()
                .executed
        );
        let _missing_tools: Vec<_> = [
            crate::genomes::MAKEBLASTDB_ENV_BIN,
            crate::genomes::BLASTDBCMD_ENV_BIN,
            crate::genomes::BLASTN_ENV_BIN,
        ]
        .into_iter()
        .map(|key| {
            crate::tool_overrides::ScopedToolOverrideGuard::set(
                key,
                "gentle-missing-blast-test-tool",
            )
        })
        .collect();
        generate_tutorial_docs(&source, &manifest, &second_out, repo_root)
            .expect("second generation should pass");
        let first = directory_bytes_map(&first_out).expect("collect first outputs");
        let second = directory_bytes_map(&second_out).expect("collect second outputs");
        assert_eq!(
            first, second,
            "tutorial generation output should be deterministic"
        );
    }

    #[test]
    fn tutorial_step_headings_preserve_accessions_ranges_paths_and_complete_instructions() {
        let mut chapter = minimal_tutorial_chapter("heading_contract");
        for instruction in [
            "Fetch GenBank accession NM_001126241.3.",
            "Open test_files/pGEX_3X.fasta.",
            "Paint the upstream window 61720..62000, then inspect chr1:62000.",
            "Inspect A. Keep the complete instruction, including its second sentence.",
            "Open Patterns -> PCR Designer with the current selection before adjusting the flank windows for the selected core region.",
        ] {
            assert_eq!(
                tutorial_step_heading(&chapter, 0, instruction),
                instruction.trim_end_matches('.')
            );
        }
        chapter.step_titles.push("Open the PCR Designer".into());
        assert_eq!(
            tutorial_step_heading(&chapter, 0, "A longer fallback instruction."),
            "Open the PCR Designer"
        );
    }

    #[test]
    fn tutorial_walkthrough_distinguishes_terminal_commands_from_gui_shell_intents() {
        let mut chapter = minimal_tutorial_chapter("interface_contract");
        chapter.gui_steps = vec!["Open the PCR Designer.".into()];
        chapter.cli_steps = vec!["gentle_cli shell 'ui open pcr-design'".into()];
        let markdown = render_tutorial_gui_steps(&chapter, Path::new("."));
        assert!(markdown.contains("**CLI (terminal)**"));
        assert!(!markdown.contains("**CLI / GUI Shell**"));
        assert!(markdown.contains("without the executable prefix or outer quotes"));
        assert!(markdown.contains("a headless CLI returns the UI intent but does not open a GUI"));
        assert!(markdown.contains("does not inherit the open GUI project's unsaved state"));
        assert!(markdown.contains("a listing command only inspects results"));
    }

    #[test]
    fn tutorial_cartoon_checkpoint_keeps_contract_and_nonclaim_together() {
        let mut chapter = minimal_tutorial_chapter("cartoon_contract");
        chapter.cartoon_checkpoints = vec![TutorialCartoonCheckpoint {
            id: "desired-target".into(),
            role: TutorialCartoonRole::DesiredTarget,
            contract: "gentle.desired_construct_target.v1".into(),
            learner_check: "Keep the unknown insert explicit.".into(),
            establishes: vec!["The intended component order.".into()],
            nonclaims: vec!["That source material exists.".into()],
        }];

        let markdown = render_tutorial_cartoon_checkpoints(&chapter);
        assert!(markdown.contains("## Cartoon Interface Checkpoints"));
        assert!(markdown.contains("Desired target: `desired-target`"));
        assert!(markdown.contains("`gentle.desired_construct_target.v1`"));
        assert!(markdown.contains("Establishes: The intended component order."));
        assert!(markdown.contains("Does not establish: That source material exists."));
    }

    #[test]
    fn tutorial_outer_agent_replay_binds_workflow_and_separates_gui_state() {
        let chapter = minimal_tutorial_chapter("outer_agent_contract");
        let workflow_path = "docs/examples/workflows/minimal_example.json";
        let markdown = render_tutorial_outer_agent_replay(&chapter, workflow_path);

        assert!(markdown.contains("## Ask an Outer Agent (MCP or ClawBio/OpenClaw)"));
        assert!(markdown.contains("does not inherit the unsaved GUI project"));
        assert!(markdown.contains(workflow_path));
        assert!(markdown.contains("/tmp/gentle-outer-agent-contract.state.json"));
        assert!(markdown.contains("gentle.clawbio_skill_request.v1"));
        assert!(markdown.contains("proposal/approval boundary"));
        assert!(markdown.contains("does not invoke an agent or grant approval"));
        assert!(markdown.contains("\"timeout_secs\": 300"));
    }

    #[test]
    fn tutorial_outer_agent_replay_allows_online_cache_preparation() {
        let mut chapter = minimal_tutorial_chapter("online_outer_agent_contract");
        chapter.tier = TutorialTier::Online;
        let markdown = render_tutorial_outer_agent_replay(
            &chapter,
            "docs/examples/workflows/prepare_reference_genome_online.json",
        );

        assert!(markdown.contains("\"timeout_secs\": 7200"));
    }

    #[test]
    fn tutorial_generated_chapter_includes_narrative_concepts_and_objectives() {
        let _blast_tools = tutorial_blast_tools();
        let _serial = lock_jaspar_registry_for_test();
        crate::tf_motifs::reload_builtin_for_test();
        let source = example_dir();
        let manifest = tutorial_manifest_path();
        let repo_root = Path::new(".");
        let out_dir = TempDir::new().expect("create temp dir");
        let generated = out_dir.path().join("generated");
        generate_tutorial_docs(&source, &manifest, &generated, repo_root)
            .expect("tutorial generation should pass");
        let readme = generated.join("README.md");
        let readme_markdown = std::fs::read_to_string(&readme).expect("read generated README");
        assert!(readme_markdown.contains("reference material - not first-time walkthroughs"));
        assert!(readme_markdown.contains("guided walkthroughs in [`../README.md`](../README.md)"));
        assert!(readme_markdown.contains("### Sequence Basics & Lineage"));
        assert!(readme_markdown.contains("`02.01` [Load FASTA, branch, and reverse-complement]"));
        assert!(readme_markdown.contains("review `unreviewed`"));

        let chapter = generated.join("chapters/02-01_load_branch_reverse_complement_pgex_fasta.md");
        let markdown = std::fs::read_to_string(&chapter).expect("read generated chapter markdown");
        assert!(markdown.starts_with("---\nchapter_id: "));
        assert!(markdown.contains("## What You Will Accomplish"));
        assert!(markdown.contains("## Applied Concepts"));
        assert!(!markdown.contains("Reoccurs in:"));
        assert!(markdown.contains("## Walkthrough: GUI, CLI and Inner Agent"));
        assert!(markdown.contains("**Ask the inner agent**"));
        assert!(markdown.contains("Do not execute it until I approve."));
        assert!(markdown.contains("## Ask an Outer Agent (MCP or ClawBio/OpenClaw)"));
        assert!(
            markdown
                .contains("docs/examples/workflows/load_branch_reverse_complement_pgex_fasta.json")
        );
        assert!(markdown.contains("does not inherit the unsaved GUI project"));

        let contributor_chapter =
            generated.join("chapters/01-02_contribute_to_gentle_development.md");
        let contributor_markdown = std::fs::read_to_string(&contributor_chapter)
            .expect("read contributor chapter markdown");
        assert!(
            !contributor_markdown.contains("## Ask an Outer Agent (MCP or ClawBio/OpenClaw)"),
            "the explicitly opted-out contributor chapter must not advertise an outer-agent replay"
        );
        assert!(markdown.contains("## Parameters That Matter"));
        assert!(
            markdown
                .find("## Walkthrough: GUI, CLI and Inner Agent")
                .unwrap()
                < markdown.find("## Parameters That Matter").unwrap()
        );
        assert!(markdown.contains("## Tutorial Provenance"));
        assert!(markdown.contains("review_status: "));
        assert!(markdown.contains("review_stale: "));
        assert!(markdown.contains("review_issue_template_path: "));
        assert!(markdown.contains("## Feedback"));

        let online_chapter = generated.join("chapters/05-02_prepare_reference_genome_online.md");
        let online_markdown =
            std::fs::read_to_string(&online_chapter).expect("read online chapter markdown");
        assert!(online_markdown.contains("> **How to Run This Locally**"));
        assert!(online_markdown.contains("### Step 1:"));
        assert!(
            online_markdown
                .contains("**CLI (terminal)**\n\n```bash\nGENTLE_TEST_ONLINE=1 gentle_cli")
        );
        assert!(online_markdown.contains("**Expected**\n\n>"));
        assert!(!online_markdown.contains("## Complete Workflow Replay"));

        let simple_pcr_chapter = generated.join("chapters/04-01_simple_pcr_selection_gui.md");
        let simple_pcr_markdown =
            std::fs::read_to_string(&simple_pcr_chapter).expect("read simple PCR chapter markdown");
        assert!(simple_pcr_markdown.contains("See also: guided walkthrough"));
        assert!(simple_pcr_markdown.contains("../../04-01_simple_pcr_selection_gui.md"));

        let promoter_chapter =
            generated.join("chapters/08-03_promoter_design_artifact_slice_offline.md");
        let promoter_markdown =
            std::fs::read_to_string(&promoter_chapter).expect("read promoter chapter markdown");
        assert!(promoter_markdown.contains("**Prerequisites:** Read [Chapter 1:"));
        assert!(promoter_markdown.contains("### Step 8:"));
        assert!(promoter_markdown.contains("**CLI (terminal)**\n\n```bash\ngentle_cli"));
        assert!(promoter_markdown.contains("CLI snippets assume an installed `gentle_cli`"));
        assert!(promoter_markdown.contains("**Expected**\n\n> `tfbs_score_tracks.svg`"));
        assert!(!promoter_markdown.contains("## Command Equivalent (After GUI)"));
        assert!(promoter_markdown.contains("## What This Chapter Produces"));
        assert!(promoter_markdown.contains("> SVG text labels:"));
        assert!(promoter_markdown.contains(
            "![TFBS score tracks across the synthetic TP73 promoter slice.](../artifacts/promoter_design_artifact_slice_offline/artifacts/tp73_promoter_artifact_demo.tfbs_score_tracks.svg)"
        ));
        assert!(promoter_markdown.contains("Embedded above near Step 8"));
        let step_8 = promoter_markdown.find("### Step 8:").unwrap();
        let figure = promoter_markdown
            .find("![TFBS score tracks across")
            .unwrap();
        let step_9 = promoter_markdown.find("### Step 9:").unwrap();
        assert!(
            step_8 < figure && figure < step_9,
            "declared graphic should render inline at the step it illustrates"
        );
        assert!(promoter_markdown.contains("schema: `gentle.promoter_artifact_manifest.v1`"));
    }

    #[test]
    fn tutorial_cdna_genomic_demo_markdown_image_links_exist() {
        let tutorial_path = PathBuf::from("docs/tutorial/02-03_tp73_cdna_genomic_dotplot_gui.md");
        let tutorial_text =
            fs::read_to_string(&tutorial_path).expect("read TP73 cDNA/genomic tutorial");
        let targets = markdown_image_targets(&tutorial_text);
        assert!(
            !targets.is_empty(),
            "expected markdown image references in {}",
            display_path(&tutorial_path)
        );
        let parent = tutorial_path
            .parent()
            .expect("tutorial path should have parent");
        for target in targets {
            if target.starts_with("http://")
                || target.starts_with("https://")
                || target.starts_with("data:")
            {
                continue;
            }
            let resolved = if Path::new(&target).is_absolute() {
                PathBuf::from(&target)
            } else {
                parent.join(&target)
            };
            assert!(
                resolved.exists(),
                "markdown image target '{}' in '{}' does not exist (resolved: '{}')",
                target,
                display_path(&tutorial_path),
                display_path(&resolved)
            );
        }
    }

    #[test]
    fn rewrite_example_paths_handles_isoform_panel_io() {
        let example = WorkflowExample {
            schema: WORKFLOW_EXAMPLE_SCHEMA.to_string(),
            id: "isoform_path_rewrite_test".to_string(),
            title: "isoform path rewrite test".to_string(),
            summary: String::new(),
            test_mode: ExampleTestMode::Skip,
            required_files: vec!["assets/panels/tp53_isoforms_v1.json".to_string()],
            tags: vec![],
            workflow: Workflow {
                run_id: "isoform_path_rewrite_test".to_string(),
                ops: vec![
                    Operation::ImportIsoformPanel {
                        seq_id: "seq_a".to_string(),
                        panel_path: "assets/panels/tp53_isoforms_v1.json".to_string(),
                        panel_id: Some("tp53_isoforms_v1".to_string()),
                        strict: false,
                    },
                    Operation::RenderIsoformArchitectureSvg {
                        seq_id: "seq_a".to_string(),
                        panel_id: "tp53_isoforms_v1".to_string(),
                        expression_tsv_path: None,
                        path: "exports/tp53_isoform.svg".to_string(),
                    },
                ],
            },
        };
        let repo_root = std::env::current_dir().expect("cwd");
        let run_dir = TempDir::new().expect("temp run dir");
        let rewritten =
            rewrite_example_paths_for_execution(&example, repo_root.as_path(), run_dir.path())
                .expect("rewrite should succeed");
        match &rewritten.workflow.ops[0] {
            Operation::ImportIsoformPanel { panel_path, .. } => {
                assert!(
                    Path::new(panel_path).is_absolute(),
                    "panel path should be rewritten to absolute path"
                );
            }
            other => panic!("unexpected operation: {other:?}"),
        }
        match &rewritten.workflow.ops[1] {
            Operation::RenderIsoformArchitectureSvg { path, .. } => {
                assert!(
                    path.starts_with(&display_path(run_dir.path())),
                    "render output path should be rewritten into run dir"
                );
            }
            other => panic!("unexpected operation: {other:?}"),
        }
    }

    #[test]
    fn rewrite_example_paths_handles_gene_transcript_assay_routine_io() {
        let example = WorkflowExample {
            schema: WORKFLOW_EXAMPLE_SCHEMA.to_string(),
            id: "gene_transcript_assay_routine_path_rewrite_test".to_string(),
            title: "gene transcript assay routine path rewrite test".to_string(),
            summary: String::new(),
            test_mode: ExampleTestMode::Skip,
            required_files: vec!["fixtures/isoform_evidence.json".to_string()],
            tags: vec![],
            workflow: Workflow {
                run_id: "gene_transcript_assay_routine_path_rewrite_test".to_string(),
                ops: vec![Operation::ComposeGeneTranscriptAssayRoutine {
                    request: GeneTranscriptAssayRoutineRequest {
                        label: "Synthetic routine".to_string(),
                        isoform_evidence_path: "fixtures/isoform_evidence.json".to_string(),
                        transcript_assay_panel_report_ids: vec!["panel_a".to_string()],
                        ..GeneTranscriptAssayRoutineRequest::default()
                    },
                    path: Some("artifacts/routine.json".to_string()),
                }],
            },
        };
        let repo_root = std::env::current_dir().expect("cwd");
        let run_dir = TempDir::new().expect("temp run dir");
        let rewritten =
            rewrite_example_paths_for_execution(&example, repo_root.as_path(), run_dir.path())
                .expect("rewrite should succeed");

        match &rewritten.workflow.ops[0] {
            Operation::ComposeGeneTranscriptAssayRoutine { request, path } => {
                assert!(Path::new(&request.isoform_evidence_path).is_absolute());
                assert!(
                    path.as_deref()
                        .is_some_and(|path| path.starts_with(&display_path(run_dir.path())))
                );
            }
            other => panic!("unexpected operation: {other:?}"),
        }
    }

    #[test]
    fn rewrite_example_paths_normalizes_only_digest_matching_crlf_input() {
        let repo_root = TempDir::new().expect("temp repo root");
        let run_dir = TempDir::new().expect("temp run dir");
        let fixture_path = repo_root.path().join("fixtures/isoform_evidence.json");
        fs::create_dir_all(fixture_path.parent().expect("fixture parent"))
            .expect("create fixture parent");
        let lf_content = "{\n  \"schema\": \"synthetic.fixture.v1\"\n}\n";
        let expected_sha256 = crate::digest_utils::sha256_prefixed_bytes(lf_content.as_bytes());
        fs::write(&fixture_path, lf_content.replace('\n', "\r\n")).expect("write CRLF fixture");

        let build_example = |expected_sha256: String| WorkflowExample {
            schema: WORKFLOW_EXAMPLE_SCHEMA.to_string(),
            id: "digest_pinned_crlf_rewrite_test".to_string(),
            title: "digest-pinned CRLF rewrite test".to_string(),
            summary: String::new(),
            test_mode: ExampleTestMode::Skip,
            required_files: vec!["fixtures/isoform_evidence.json".to_string()],
            tags: vec![],
            workflow: Workflow {
                run_id: "digest_pinned_crlf_rewrite_test".to_string(),
                ops: vec![Operation::ComposeGeneTranscriptAssayRoutine {
                    request: GeneTranscriptAssayRoutineRequest {
                        label: "Synthetic routine".to_string(),
                        isoform_evidence_path: "fixtures/isoform_evidence.json".to_string(),
                        expected_isoform_evidence_sha256: Some(expected_sha256),
                        ..GeneTranscriptAssayRoutineRequest::default()
                    },
                    path: None,
                }],
            },
        };

        let rewritten = rewrite_example_paths_for_execution(
            &build_example(expected_sha256.clone()),
            repo_root.path(),
            run_dir.path(),
        )
        .expect("matching normalized digest should stage input");
        let Operation::ComposeGeneTranscriptAssayRoutine { request, .. } =
            &rewritten.workflow.ops[0]
        else {
            panic!("unexpected operation: {:?}", rewritten.workflow.ops[0]);
        };
        assert!(
            request
                .isoform_evidence_path
                .starts_with(&display_path(&run_dir.path().join("normalized-inputs")))
        );
        let staged = fs::read(&request.isoform_evidence_path).expect("read staged LF input");
        assert_eq!(staged, lf_content.as_bytes());
        assert_eq!(
            crate::digest_utils::sha256_prefixed_bytes(&staged),
            expected_sha256
        );

        fs::write(
            &fixture_path,
            lf_content
                .replace("synthetic.fixture.v1", "changed.fixture.v1")
                .replace('\n', "\r\n"),
        )
        .expect("write semantically changed CRLF fixture");
        let rewritten = rewrite_example_paths_for_execution(
            &build_example(expected_sha256),
            repo_root.path(),
            run_dir.path(),
        )
        .expect("mismatched digest should retain engine validation path");
        let Operation::ComposeGeneTranscriptAssayRoutine { request, .. } =
            &rewritten.workflow.ops[0]
        else {
            panic!("unexpected operation: {:?}", rewritten.workflow.ops[0]);
        };
        assert_eq!(
            request.isoform_evidence_path,
            display_path(&fixture_path),
            "semantic mismatches must not be normalized around engine digest validation"
        );
    }

    #[test]
    fn rewrite_example_paths_handles_cutrun_catalog_status_and_cache() {
        let example = WorkflowExample {
            schema: WORKFLOW_EXAMPLE_SCHEMA.to_string(),
            id: "cutrun_path_rewrite_test".to_string(),
            title: "CUT&RUN path rewrite test".to_string(),
            summary: String::new(),
            test_mode: ExampleTestMode::Skip,
            required_files: vec!["assets/cutrun.json".to_string()],
            tags: vec![],
            workflow: Workflow {
                run_id: "cutrun_path_rewrite_test".to_string(),
                ops: vec![
                    Operation::ListCutRunDatasets {
                        filter: Some("TP73".to_string()),
                        catalog_path: Some("assets/cutrun.json".to_string()),
                    },
                    Operation::ShowCutRunDatasetStatus {
                        dataset_id: "tp73_release_smoke_synthetic".to_string(),
                        catalog_path: Some("assets/cutrun.json".to_string()),
                        cache_dir: Some("artifacts/cutrun_cache".to_string()),
                    },
                ],
            },
        };
        let repo_root = std::env::current_dir().expect("cwd");
        let run_dir = TempDir::new().expect("temp run dir");
        let rewritten =
            rewrite_example_paths_for_execution(&example, repo_root.as_path(), run_dir.path())
                .expect("rewrite should succeed");

        for op in &rewritten.workflow.ops {
            let catalog_path = match op {
                Operation::ListCutRunDatasets { catalog_path, .. }
                | Operation::ShowCutRunDatasetStatus { catalog_path, .. } => catalog_path
                    .as_deref()
                    .expect("CUT&RUN catalog path should remain present"),
                other => panic!("unexpected operation: {other:?}"),
            };
            assert!(Path::new(catalog_path).is_absolute());
        }
        match &rewritten.workflow.ops[1] {
            Operation::ShowCutRunDatasetStatus { cache_dir, .. } => assert!(
                cache_dir
                    .as_deref()
                    .is_some_and(|path| path.starts_with(&display_path(run_dir.path())))
            ),
            other => panic!("unexpected operation: {other:?}"),
        }
    }

    #[test]
    fn rewrite_example_paths_handles_region_homology_io() {
        let example = WorkflowExample {
            schema: WORKFLOW_EXAMPLE_SCHEMA.to_string(),
            id: "region_homology_path_rewrite_test".to_string(),
            title: "region homology path rewrite test".to_string(),
            summary: String::new(),
            test_mode: ExampleTestMode::Skip,
            required_files: vec!["assets/genomes.json".to_string()],
            tags: vec![],
            workflow: Workflow {
                run_id: "region_homology_path_rewrite_test".to_string(),
                ops: vec![
                    Operation::ScreenGenomicRegionHomology {
                        request: gentle_protocol::GenomicRegionHomologyScreenRequest {
                            catalog_path: Some("assets/genomes.json".to_string()),
                            cache_dir: Some("artifacts/genome_cache".to_string()),
                            ..Default::default()
                        },
                        path: Some("artifacts/homology.json".to_string()),
                    },
                    Operation::RenderGenomicRegionHomologySvg {
                        report: Box::default(),
                        path: "artifacts/homology.svg".to_string(),
                    },
                    Operation::AssessPromoterConservedModules {
                        request: Default::default(),
                        path: Some("artifacts/modules.json".to_string()),
                    },
                ],
            },
        };
        let repo_root = std::env::current_dir().expect("cwd");
        let run_dir = TempDir::new().expect("temp run dir");
        let rewritten =
            rewrite_example_paths_for_execution(&example, repo_root.as_path(), run_dir.path())
                .expect("rewrite should succeed");

        match &rewritten.workflow.ops[0] {
            Operation::ScreenGenomicRegionHomology { request, path } => {
                assert!(
                    request
                        .catalog_path
                        .as_deref()
                        .is_some_and(|value| Path::new(value).is_absolute())
                );
                assert!(
                    request
                        .cache_dir
                        .as_deref()
                        .is_some_and(|value| value.starts_with(&display_path(run_dir.path())))
                );
                assert!(
                    path.as_deref()
                        .is_some_and(|value| value.starts_with(&display_path(run_dir.path())))
                );
            }
            other => panic!("unexpected operation: {other:?}"),
        }
        for op in &rewritten.workflow.ops[1..] {
            let path = match op {
                Operation::RenderGenomicRegionHomologySvg { path, .. } => Some(path.as_str()),
                Operation::AssessPromoterConservedModules { path, .. } => path.as_deref(),
                other => panic!("unexpected operation: {other:?}"),
            };
            assert!(path.is_some_and(|value| value.starts_with(&display_path(run_dir.path()))));
        }
    }

    #[test]
    fn rewrite_example_paths_handles_promoter_and_handoff_outputs() {
        let example = WorkflowExample {
            schema: WORKFLOW_EXAMPLE_SCHEMA.to_string(),
            id: "promoter_output_rewrite_test".to_string(),
            title: "promoter output rewrite test".to_string(),
            summary: String::new(),
            test_mode: ExampleTestMode::Skip,
            required_files: vec![],
            tags: vec![],
            workflow: Workflow {
                run_id: "promoter_output_rewrite_test".to_string(),
                ops: vec![
                    Operation::SummarizeAlternativePromoterComparison {
                        input: "seq_a".to_string(),
                        gene_label: Some("TP73".to_string()),
                        transcript_id: None,
                        promoter_upstream_bp: 40,
                        promoter_downstream_bp: 15,
                        path: Some("artifacts/alt_promoters.json".to_string()),
                    },
                    Operation::SummarizePromoterEvidenceMatrix {
                        input: "seq_a".to_string(),
                        gene_label: Some("TP73".to_string()),
                        transcript_id: None,
                        promoter_upstream_bp: 40,
                        promoter_downstream_bp: 15,
                        include_feature_overlaps: true,
                        path: Some("artifacts/evidence_matrix.json".to_string()),
                    },
                    Operation::SummarizeIsoformPromoterComparison {
                        input: "seq_a".to_string(),
                        gene_label: Some("TP73".to_string()),
                        transcript_id: None,
                        promoter_upstream_bp: 40,
                        promoter_downstream_bp: 15,
                        include_feature_overlaps: true,
                        path: Some("artifacts/isoform_promoters.json".to_string()),
                    },
                    Operation::SummarizePromoterExpressionEvidence {
                        input: "seq_a".to_string(),
                        gene_label: Some("TP73".to_string()),
                        transcript_id: None,
                        promoter_upstream_bp: 40,
                        promoter_downstream_bp: 15,
                        expression_rows: vec![],
                        expression_source_label: Some("demo_expression".to_string()),
                        path: Some("artifacts/expression_evidence.json".to_string()),
                    },
                    Operation::ExportPromoterArtifactManifest {
                        input: "seq_a".to_string(),
                        gene_label: Some("TP73".to_string()),
                        artifacts: vec![crate::engine::PromoterArtifactManifestEntry {
                            artifact_id: "evidence_matrix".to_string(),
                            artifact_kind: "promoter_evidence_matrix".to_string(),
                            path: "evidence_matrix.json".to_string(),
                            schema_hint: Some("gentle.promoter_evidence_matrix.v1".to_string()),
                            label: None,
                            recommended_use: None,
                            required: false,
                        }],
                        path: "artifacts/promoter_manifest.json".to_string(),
                    },
                    Operation::ExportLabAssistantInstructions {
                        path: "artifacts/handoff.md".to_string(),
                        run_id: None,
                        title: None,
                        audience: None,
                        format: None,
                    },
                ],
            },
        };
        let repo_root = std::env::current_dir().expect("cwd");
        let run_dir = TempDir::new().expect("temp run dir");
        let rewritten =
            rewrite_example_paths_for_execution(&example, repo_root.as_path(), run_dir.path())
                .expect("rewrite should succeed");
        for op in &rewritten.workflow.ops {
            let path = match op {
                Operation::SummarizeAlternativePromoterComparison { path, .. }
                | Operation::SummarizePromoterEvidenceMatrix { path, .. }
                | Operation::SummarizeIsoformPromoterComparison { path, .. }
                | Operation::SummarizePromoterExpressionEvidence { path, .. } => path
                    .as_deref()
                    .expect("optional path should remain present"),
                Operation::ExportPromoterArtifactManifest { path, .. } => path.as_str(),
                Operation::ExportLabAssistantInstructions { path, .. } => path.as_str(),
                other => panic!("unexpected operation: {other:?}"),
            };
            assert!(
                path.starts_with(&display_path(run_dir.path())),
                "output path should be rewritten into run dir: {path}"
            );
            if let Operation::ExportPromoterArtifactManifest { artifacts, .. } = op {
                assert_eq!(artifacts[0].path, "evidence_matrix.json");
            }
        }
    }

    #[test]
    fn promoter_manifest_paths_match_in_direct_and_tutorial_replay() {
        let example: WorkflowExample = serde_json::from_slice(
            &fs::read(example_dir().join("promoter_design_artifact_slice_offline.json"))
                .expect("canonical promoter workflow"),
        )
        .expect("workflow JSON");
        let repo_root = std::env::current_dir().expect("cwd");
        let component_names = [
            "tp73_promoter_artifact_demo.alternative_promoters.json",
            "tp73_promoter_artifact_demo.evidence_matrix.json",
            "tp73_promoter_artifact_demo.isoform_promoter_comparison.json",
            "tp73_promoter_artifact_demo.promoter_expression_evidence.json",
            "tp73_promoter_artifact_demo.tfbs_score_tracks.svg",
            "tp73_promoter_artifact_demo.tfbs_similarity.json",
        ];
        for replay in [false, true] {
            let run_dir = TempDir::new().expect("isolated output root");
            let prepared = if replay {
                rewrite_example_paths_for_execution(&example, &repo_root, run_dir.path())
                    .expect("tutorial replay paths")
            } else {
                example.clone()
            };
            let mut operation = prepared
                .workflow
                .ops
                .into_iter()
                .find(|op| matches!(op, Operation::ExportPromoterArtifactManifest { .. }))
                .expect("canonical manifest operation");
            if let Operation::ExportPromoterArtifactManifest { path, .. } = &mut operation
                && !replay
            {
                // Relocate only the destination, as a direct caller can do;
                // component references must not require the tutorial adapter.
                *path = display_path(&run_dir.path().join(&*path));
            }
            let artifacts = run_dir.path().join("artifacts");
            fs::create_dir_all(&artifacts).expect("artifact directory");
            // Synthetic placeholders exercise path existence, not biology or
            // content validation. They are removed with the temporary root.
            for name in component_names {
                fs::write(artifacts.join(name), "synthetic artifact\n")
                    .expect("component placeholder");
            }
            let mut state = ProjectState::default();
            state.sequences.insert(
                "tp73_promoter_artifact_demo".to_string(),
                crate::dna_sequence::DNAsequence::from_sequence("ACGT").expect("synthetic DNA"),
            );
            let result = GentleEngine::from_state(state)
                .apply(operation)
                .expect("export through public operation");
            let report = result.promoter_artifact_manifest.expect("manifest report");
            assert_eq!(report.present_artifact_count, 6, "replay={replay}");
            assert_eq!(report.missing_required_artifact_count, 0, "replay={replay}");
            assert!(report.warnings.is_empty(), "replay={replay}");
            assert_eq!(
                report
                    .artifacts
                    .iter()
                    .map(|row| row.path.as_str())
                    .collect::<Vec<_>>(),
                component_names,
                "replay={replay}"
            );
            let manifest_path =
                artifacts.join("tp73_promoter_artifact_demo.promoter_artifact_manifest.json");
            let persisted: serde_json::Value =
                serde_json::from_slice(&fs::read(manifest_path).expect("saved manifest"))
                    .expect("manifest JSON");
            assert_eq!(
                persisted,
                serde_json::to_value(report).expect("result JSON")
            );
        }
    }

    #[test]
    fn historical_panel_comparison_ignores_only_valid_generator_identity() {
        for path in HISTORICAL_PANEL_REPORTS {
            let expected = fs::read(tutorial_output_dir().join(path)).unwrap();
            let mut current: Value = serde_json::from_slice(&expected).unwrap();
            set_test_panel_generator(
                &mut current,
                env!("CARGO_PKG_VERSION"),
                crate::about::GENTLE_SOURCE_REVISION,
            );
            let current_bytes = serde_json::to_vec(&current).unwrap();
            assert!(tutorial_generated_bytes_equal(
                path,
                &expected,
                &current_bytes
            ));
            assert!(tutorial_generated_bytes_equal(
                path,
                String::from_utf8(expected.clone())
                    .unwrap()
                    .replace('\n', "\r\n")
                    .as_bytes(),
                &current_bytes
            ));
            assert!(!tutorial_generated_bytes_equal(
                "artifacts/unrelated.report.json",
                &expected,
                &current_bytes
            ));

            for pointer in [
                "/max_amplicon_bp",
                "/operation_sha256",
                "/selected_assays/0/primer_pair",
                "/selected_assays/0/primer_pair_summary/tm_delta_c",
                "/selected_assays/0/primer_pair_summary/provenance/annotation_release",
                "/unresolved_group_pairs",
            ] {
                let mut changed = current.clone();
                *changed.pointer_mut(pointer).expect("retained field") =
                    Value::String("changed".into());
                assert!(
                    !tutorial_generated_bytes_equal(
                        path,
                        &expected,
                        &serde_json::to_vec(&changed).unwrap()
                    ),
                    "{path}: {pointer}"
                );
            }
            for pointer in [
                "/schema",
                "/selected_assays/0/primer_pair_summary/schema",
                "/selected_assays/0/primer_pair_summary/provenance/gentle_version",
                "/selected_assays/0/primer_pair_summary/selection_audit_generator_revision",
            ] {
                for bad in [
                    Value::Null,
                    Value::String(String::new()),
                    Value::String("garbage".into()),
                ] {
                    let mut changed = current.clone();
                    *changed.pointer_mut(pointer).unwrap() = bad;
                    assert!(
                        !tutorial_generated_bytes_equal(
                            path,
                            &expected,
                            &serde_json::to_vec(&changed).unwrap()
                        ),
                        "{path}: {pointer}"
                    );
                    assert!(
                        tutorial_panel_comparison_value(
                            &serde_json::to_vec(&changed).unwrap(),
                            false
                        )
                        .is_none()
                    );
                }
            }
            let mut missing = current.clone();
            missing["selected_assays"][0]["primer_pair_summary"]["provenance"]
                .as_object_mut()
                .unwrap()
                .remove("gentle_version");
            assert!(
                tutorial_panel_comparison_value(&serde_json::to_vec(&missing).unwrap(), false)
                    .is_none()
            );

            let mut mixed = current.clone();
            let mut other = mixed["selected_assays"][0].clone();
            other["primer_pair_summary"]["provenance"]["gentle_version"] =
                Value::String("0.0.0".into());
            other["primer_pair_summary"]["selection_audit_generator_revision"] =
                Value::String("0.0.0".into());
            mixed["selected_assays"].as_array_mut().unwrap().push(other);
            assert!(
                tutorial_panel_comparison_value(&serde_json::to_vec(&mixed).unwrap(), false)
                    .is_none(),
                "individually valid but mixed identities must be rejected"
            );

            let mut stale = current.clone();
            set_test_panel_generator(&mut stale, "0.0.0", "0.0.0");
            assert!(!tutorial_generated_bytes_equal(
                path,
                &expected,
                &serde_json::to_vec(&stale).unwrap()
            ));
            let mut wrong_revision = current.clone();
            set_test_panel_generator(
                &mut wrong_revision,
                env!("CARGO_PKG_VERSION"),
                &format!("{}+git.abcdef0", env!("CARGO_PKG_VERSION")),
            );
            assert!(!tutorial_generated_bytes_equal(
                path,
                &expected,
                &serde_json::to_vec(&wrong_revision).unwrap()
            ));

            // Fields with the same name outside the two authorized locations
            // remain ordinary result data, not a recursive ignore list.
            let mut extra_expected: Value = serde_json::from_slice(&expected).unwrap();
            extra_expected["gentle_version"] = Value::String("original".into());
            current["gentle_version"] = Value::String("changed".into());
            assert!(!tutorial_generated_bytes_equal(
                path,
                &serde_json::to_vec(&extra_expected).unwrap(),
                &serde_json::to_vec(&current).unwrap()
            ));
        }
    }

    fn set_test_panel_generator(report: &mut Value, version: &str, revision: &str) {
        for field in ["selected_assays", "short_sybr_junction_assays"] {
            for assay in report[field].as_array_mut().unwrap() {
                assay["primer_pair_summary"]["provenance"]["gentle_version"] =
                    Value::String(version.into());
                assay["primer_pair_summary"]["selection_audit_generator_revision"] =
                    Value::String(revision.into());
            }
        }
    }

    fn test_panel_ledger(files: &mut BTreeMap<String, Vec<u8>>) {
        let checksums: BTreeMap<_, _> = files
            .iter()
            .filter(|(path, _)| path.as_str() != "report.json")
            .map(|(path, bytes)| (path.clone(), crate::digest_utils::sha256_hex_bytes(bytes)))
            .collect();
        files.insert(
            "report.json".into(),
            serde_json::to_vec(&serde_json::json!({
                "schema": TUTORIAL_GENERATION_REPORT_SCHEMA,
                "file_checksums": checksums,
                "chapter_count": 29,
            }))
            .unwrap(),
        );
    }

    #[test]
    fn historical_panel_ledger_checks_both_hashes_before_comparing_results() {
        let mut expected = BTreeMap::new();
        let mut actual = BTreeMap::new();
        for path in HISTORICAL_PANEL_REPORTS {
            let bytes = fs::read(tutorial_output_dir().join(path)).unwrap();
            let mut current: Value = serde_json::from_slice(&bytes).unwrap();
            set_test_panel_generator(
                &mut current,
                env!("CARGO_PKG_VERSION"),
                crate::about::GENTLE_SOURCE_REVISION,
            );
            expected.insert(path.into(), bytes);
            actual.insert(path.into(), serde_json::to_vec(&current).unwrap());
        }
        for files in [&mut expected, &mut actual] {
            files.insert("unrelated.json".into(), b"{}".to_vec());
            test_panel_ledger(files);
        }
        assert!(tutorial_generation_ledger_equal(&expected, &actual));
        for corrupt_expected in [true, false] {
            let mut left = expected.clone();
            let mut right = actual.clone();
            let files = if corrupt_expected {
                &mut left
            } else {
                &mut right
            };
            let mut ledger: Value = serde_json::from_slice(&files["report.json"]).unwrap();
            ledger["file_checksums"][HISTORICAL_PANEL_REPORTS[0]] = Value::String("wrong".into());
            files.insert("report.json".into(), serde_json::to_vec(&ledger).unwrap());
            assert!(!tutorial_generation_ledger_equal(&left, &right));
        }
        let mut changed = actual.clone();
        let mut report: Value =
            serde_json::from_slice(&changed[HISTORICAL_PANEL_REPORTS[0]]).unwrap();
        report["max_amplicon_bp"] = serde_json::json!(1);
        changed.insert(
            HISTORICAL_PANEL_REPORTS[0].into(),
            serde_json::to_vec(&report).unwrap(),
        );
        test_panel_ledger(&mut changed);
        assert!(
            !tutorial_generation_ledger_equal(&expected, &changed),
            "fresh valid hash must not hide a changed result"
        );
        let mut changed = actual.clone();
        changed.insert("unrelated.json".into(), b"{\"changed\":true}".to_vec());
        test_panel_ledger(&mut changed);
        assert!(!tutorial_generation_ledger_equal(&expected, &changed));
        let mut changed = actual.clone();
        let mut ledger: Value = serde_json::from_slice(&changed["report.json"]).unwrap();
        ledger["chapter_count"] = serde_json::json!(30);
        changed.insert("report.json".into(), serde_json::to_vec(&ledger).unwrap());
        assert!(
            !tutorial_generation_ledger_equal(&expected, &changed),
            "ledger metadata is not a generator-identity exception"
        );
        let mut missing = actual.clone();
        missing.remove(HISTORICAL_PANEL_REPORTS[0]);
        test_panel_ledger(&mut missing);
        assert!(!tutorial_generation_ledger_equal(&expected, &missing));
    }

    #[test]
    fn retained_tutorial_artifact_normalization_preserves_generator_identity() {
        let raw = concat!(
            "- Generated (Unix ms): `1777756509715`\n",
            "{\n",
            "  \"generated_at_unix_ms\": 1777756511961,\n",
            "  \"selection_audit_generator_revision\": \"0.1.0-internal.10+git.0123456789abcdef\"\n",
            "}\n\n"
        );
        let normalized = normalize_retained_tutorial_artifact_text(raw);
        assert!(normalized.contains("- Generated (Unix ms): `0`"));
        assert!(normalized.contains("\"generated_at_unix_ms\": 0,"));
        assert!(normalized.contains(
            "\"selection_audit_generator_revision\": \"0.1.0-internal.10+git.0123456789abcdef\""
        ));
        assert!(!normalized.contains("1777756509715"));
        assert!(!normalized.contains("1777756511961"));
        assert!(!normalized.ends_with("\n\n"));
    }

    #[test]
    fn tutorial_generated_text_comparison_accepts_crlf_checkout_content() {
        for path in [
            "README.md",
            "report.json",
            "artifacts/export.csv",
            "artifacts/figure.svg",
            "artifacts/protocol.txt",
        ] {
            assert!(
                tutorial_generated_bytes_equal(path, b"first\nsecond\n", b"first\r\nsecond\r\n"),
                "expected line-ending-insensitive comparison for {path}"
            );
        }
        assert!(!tutorial_generated_bytes_equal(
            "README.md",
            b"first\nsecond\n",
            b"first\r\nchanged\r\n"
        ));
        assert!(!tutorial_generated_bytes_equal(
            "README.md",
            b"first\nsecond\n",
            b"first\rsecond\r"
        ));
    }

    #[test]
    fn tutorial_generated_binary_comparison_remains_byte_exact() {
        assert!(!tutorial_generated_bytes_equal(
            "artifacts/preview.png",
            b"binary\nbytes",
            b"binary\r\nbytes"
        ));
        assert!(tutorial_generated_bytes_equal(
            "artifacts/preview.png",
            b"same\r\nbytes",
            b"same\r\nbytes"
        ));
    }

    #[test]
    fn tutorial_file_count_mismatch_message_lists_path_delta() {
        let mut expected = BTreeMap::new();
        expected.insert("README.md".to_string(), Vec::new());
        let mut actual = expected.clone();
        actual.insert(
            "artifacts/new_demo/artifacts/new_retained_output.md".to_string(),
            Vec::new(),
        );

        let message = tutorial_generated_file_count_mismatch_message(&expected, &actual);

        assert!(message.contains("expected 1, got 2"));
        assert!(
            message.contains(
                "generated-only files: artifacts/new_demo/artifacts/new_retained_output.md"
            )
        );
        assert!(message.contains("committed-only files: none"));
    }

    #[test]
    fn tutorial_feedback_context_identifies_generated_chapter_paths() {
        let manifest =
            load_tutorial_manifest(&tutorial_manifest_path()).expect("load tutorial manifest");
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let chapter = manifest.chapters.first().expect("at least one chapter");
        let rel_path = format!("chapters/{}", markdown_path_for_chapter(chapter));

        let context = tutorial_check_feedback_context(
            &manifest,
            &examples,
            &tutorial_source_dir(),
            &tutorial_manifest_path(),
            &tutorial_output_dir(),
            Some(&rel_path),
            None,
            "generated tutorial file differs from committed version",
        );

        assert!(context.contains("Tutorial feedback context"));
        assert!(context.contains(&format!("Tutorial id: {}", chapter.id)));
        assert!(context.contains("Source JSON: docs/tutorial/sources/"));
        assert!(context.contains("Workflow: docs/examples/workflows/"));
        assert!(context.contains("Artifact dir: docs/tutorial/generated/artifacts/"));
        assert!(context.contains("Suggested issue template: Tutorial confusion"));
    }

    #[test]
    fn tutorial_feedback_context_suggests_artifact_issue_for_svg_artifacts() {
        let manifest =
            load_tutorial_manifest(&tutorial_manifest_path()).expect("load tutorial manifest");
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let chapter = manifest.chapters.first().expect("at least one chapter");
        let rel_path = format!(
            "artifacts/{}/artifacts/example.svg",
            markdown_file_stem(&chapter.id)
        );

        let context = tutorial_check_feedback_context(
            &manifest,
            &examples,
            &tutorial_source_dir(),
            &tutorial_manifest_path(),
            &tutorial_output_dir(),
            Some(&rel_path),
            None,
            "generated tutorial artifact differs from committed version",
        );

        assert!(context.contains(&format!("Tutorial id: {}", chapter.id)));
        assert!(context.contains("Affected generated path: artifacts/"));
        assert!(context.contains("Suggested issue template: Tutorial artifact/figure problem"));
    }

    #[test]
    fn tutorial_check_passes_on_committed_tree() {
        let _blast_tools = tutorial_blast_tools();
        let _serial = lock_jaspar_registry_for_test();
        crate::tf_motifs::reload_builtin_for_test();
        check_tutorial_generated(
            &example_dir(),
            &tutorial_manifest_path(),
            &tutorial_output_dir(),
            Path::new("."),
        )
        .expect("committed tutorial output should match generator");
    }

    #[test]
    fn tutorial_core_executes_runtime() {
        let _serial = lock_jaspar_registry_for_test();
        crate::tf_motifs::reload_builtin_for_test();
        let manifest =
            load_tutorial_manifest(&tutorial_manifest_path()).expect("load tutorial manifest");
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let by_id = example_lookup(&examples);
        let repo_root = Path::new(".");
        let mut executed = 0usize;
        for chapter in &manifest.chapters {
            if chapter.tier != TutorialTier::Core {
                continue;
            }
            let loaded = by_id
                .get(&chapter.example_id)
                .expect("core chapter example should exist");
            validate_example_required_files(&loaded.example, repo_root)
                .expect("required files should exist");
            run_example_workflow(&loaded.example).expect("core example should execute");
            executed += 1;
        }
        assert!(
            executed > 0,
            "Expected at least one core chapter to execute"
        );
    }

    #[test]
    fn run_example_workflow_for_project_state_returns_sequences() {
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "load_branch_reverse_complement_pgex_fasta")
            .expect("example should exist");
        let run_dir = TempDir::new().expect("temp run dir");
        let state =
            run_example_workflow_for_project_state(&loaded.example, Path::new("."), run_dir.path())
                .expect("workflow should produce project state");
        assert!(state.sequences.contains_key("pgex_fasta"));
        assert!(state.sequences.contains_key("pgex_fasta_branch"));
        assert!(state.sequences.contains_key("pgex_fasta_branch_rc"));
    }

    #[test]
    fn gibson_arrangements_baseline_example_materializes_arrangement_ready_state() {
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "gibson_arrangements_baseline")
            .expect("arrangements tutorial example should exist");
        let run_dir = TempDir::new().expect("temp run dir");
        let state =
            run_example_workflow_for_project_state(&loaded.example, Path::new("."), run_dir.path())
                .expect("workflow should produce project state");

        assert!(state.sequences.contains_key("gibson_destination_pgex"));
        assert!(state.sequences.contains_key("gibson_insert_demo"));
        assert!(
            state
                .sequences
                .contains_key("gibson_destination_pgex_with_gibson_insert_demo")
        );

        let arrangement = state
            .container_state
            .arrangements
            .values()
            .next()
            .expect("arrangement baseline should create one arrangement");
        assert_eq!(arrangement.lane_container_ids.len(), 3);

        let lane_members = arrangement
            .lane_container_ids
            .iter()
            .map(|container_id| {
                state
                    .container_state
                    .containers
                    .get(container_id)
                    .map(|container| container.members.clone())
                    .unwrap_or_default()
            })
            .collect::<Vec<_>>();
        assert_eq!(
            lane_members,
            vec![
                vec!["gibson_destination_pgex".to_string()],
                vec!["gibson_insert_demo".to_string()],
                vec!["gibson_destination_pgex_with_gibson_insert_demo".to_string()],
            ]
        );
    }

    #[test]
    fn oe_substitution_example_materializes_staged_pcr_artifacts() {
        let examples = load_workflow_examples(&example_dir()).expect("load workflow examples");
        let loaded = examples
            .iter()
            .find(|loaded| loaded.example.id == "pcr_overlap_extension_substitution_offline")
            .expect("example should exist");
        let run_dir = TempDir::new().expect("temp run dir");
        let state =
            run_example_workflow_for_project_state(&loaded.example, Path::new("."), run_dir.path())
                .expect("workflow should produce project state");
        assert!(state.sequences.contains_key("pgex_linear"));
        let mut has_outer = false;
        let mut has_stage1_left = false;
        let mut has_stage1_right = false;
        let mut has_mutant = false;
        for seq_id in state.sequences.keys() {
            has_outer |= seq_id.contains("pgex_oe_sub_outer_fwd");
            has_stage1_left |= seq_id.contains("pgex_oe_sub_stage1_left");
            has_stage1_right |= seq_id.contains("pgex_oe_sub_stage1_right");
            has_mutant |= seq_id.contains("pgex_oe_sub_mutant");
        }
        assert!(has_outer, "expected outer primer artifact");
        assert!(has_stage1_left, "expected stage-1 left artifact");
        assert!(has_stage1_right, "expected stage-1 right artifact");
        assert!(has_mutant, "expected mutant product artifact");
    }
}
