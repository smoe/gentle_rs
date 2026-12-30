//! Genome and helper-genome infrastructure.
//!
//! This module owns catalog-driven source resolution, preparation/indexing,
//! annotation normalization, extraction, and BLAST helpers used across GUI, CLI,
//! JavaScript, and Lua adapters.
//!
//! Catalog and source-resolution model:
//! - Catalog entries describe sequence/annotation origins using local paths,
//!   remote URLs, and optional NCBI assembly/GenBank accessions.
//! - Preparation resolves those descriptors into concrete, reproducible local
//!   artifacts under the configured cache/install layout.
//! - Helper-genome catalog flows share the same preparation contracts so
//!   retrieval/extraction behavior remains adapter-equivalent.
//!
//! Preparation/indexing lifecycle and side effects:
//! - Fetch/copy sequence + annotation inputs into a prepared install directory.
//! - Build FASTA index sidecars (`.fai`), gene-index sidecars, and transcript
//!   sidecars for fast lookup.
//! - Optionally build BLAST databases and record executable/index metadata.
//! - Persist install manifest fields (sources, checksums, paths, timestamps,
//!   source types) so provenance and reuse decisions are auditable.
//! - FASTA/tabular index progress and cancellation use start/end callbacks and
//!   line-boundary checkpoints every 8 MiB, not per-line or wall-clock updates.
//!
//! Annotation parsing behavior:
//! - GenBank remains the canonical annotation import path.
//! - XML (`GBSet/GBSeq`, `INSDSet/INSDSeq`) and tabular GFF/GTF parsing are
//!   additive and normalized into shared `GenomeGeneRecord` structures
//!   consumed by engine operations.
//! - Malformed annotation lines are skipped with bounded warning summaries
//!   (including capped file/line context) rather than causing silent drift.
//! - GFF3 transcript joins use sequence + relationship ID, not public accession;
//!   shared child Parent lists attach geometry to each transcript independently.
//!
//! Extraction and BLAST contracts:
//! - Region/gene extraction is coordinate-driven and deterministic by prepared
//!   source + chromosome + range.
//! - BLAST wrappers expose typed report records and preserve tool invocation
//!   context needed for diagnostics.
//! - Expected failure modes include missing catalogs/sources, missing external
//!   binaries, malformed records, network/download issues, and caller-requested
//!   cancellation/timebox exits.

use crate::feature_location::feature_is_reverse;
use crate::ncbi_genbank_xml::{NcbiXmlDialect, parse_gbseq_xml_file_with_dialect};
use crate::primer_import_trace::{self as import_trace, Phase as ImportPhase};
use crate::runtime_status::{RuntimeStatusFrameKind, runtime_status_registry};
use flate2::read::MultiGzDecoder;
use gentle_protocol::{EngineError, ErrorCode};
pub use gentle_protocol::{PreparedCacheCleanupMode, PreparedCacheCleanupRequest};
use regex::Regex;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::ffi::OsString;
use std::fs::{self, File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Output, Stdio};
use std::sync::{Arc, Mutex, OnceLock};
use std::thread;
use std::time::Duration;
use tempfile::NamedTempFile;

#[path = "genomes/prepared_sequence_reader.rs"]
mod prepared_sequence_reader;
pub(crate) use prepared_sequence_reader::PreparedSequenceRegionReader;
#[cfg(test)]
#[path = "genomes/prepared_sequence_reader_tests.rs"]
pub(crate) mod prepared_sequence_reader_tests;

pub const DEFAULT_GENOME_CATALOG_PATH: &str = "assets/genomes.json";
pub const DEFAULT_HELPER_GENOME_CATALOG_PATH: &str = "assets/helper_genomes.json";
pub const DEFAULT_HELPER_SEMANTICS_VOCABULARY_PATH: &str =
    "assets/helper_semantics_vocabulary.json";
pub const HELPER_SEMANTICS_VOCABULARY_SCHEMA: &str = "gentle.helper_semantics_vocabulary.v1";
pub const HELPER_VECTOR_SEQUENCE_EXPECTATION_SCHEMA: &str =
    "gentle.helper_vector_sequence_expectation.v1";
pub const DEFAULT_REFERENCE_CATALOG_DISCOVERY_TOKEN: &str = "gentle://catalog/reference/default";
pub const DEFAULT_HELPER_CATALOG_DISCOVERY_TOKEN: &str = "gentle://catalog/helper/default";
pub const DEFAULT_GENOME_CACHE_DIR: &str = "data/genomes";
pub const DEFAULT_HELPER_GENOME_CACHE_DIR: &str = "data/helper_genomes";
pub const REFERENCE_GENOME_CACHE_DIR_ENV: &str = "GENTLE_REFERENCE_CACHE_DIR";
pub const HELPER_GENOME_CACHE_DIR_ENV: &str = "GENTLE_HELPER_CACHE_DIR";
pub const BUILTIN_ASSET_ROOT_ENV: &str = "GENTLE_ASSET_ROOT";
pub const SYSTEM_CONFIG_ROOT_ENV: &str = "GENTLE_SYSTEM_CONFIG_ROOT";
pub const PROJECT_ROOT_ENV: &str = "GENTLE_PROJECT_ROOT";
pub const DEFAULT_MAKEBLASTDB_BIN: &str = "makeblastdb";
pub const DEFAULT_BLASTN_BIN: &str = "blastn";
pub const DEFAULT_BLASTDBCMD_BIN: &str = "blastdbcmd";
pub const MAKEBLASTDB_ENV_BIN: &str = "GENTLE_MAKEBLASTDB_BIN";
pub const BLASTN_ENV_BIN: &str = "GENTLE_BLASTN_BIN";
pub const BLASTDBCMD_ENV_BIN: &str = "GENTLE_BLASTDBCMD_BIN";
pub const BLAST_DATABASE_INSPECTION_SCHEMA: &str = "gentle.blast_database_inspection.v1";
pub const PREPARE_BLAST_SEQUENCE_RESOURCE_SCHEMA: &str =
    "gentle.prepare_blast_sequence_resource.v1";
pub const BLAST_RESOURCE_ADOPTION_SCHEMA: &str = "gentle.blast_resource_adoption.v1";
pub const PREPARE_GENOME_TIMEOUT_SECS_ENV: &str = "GENTLE_PREPARE_GENOME_TIMEOUT_SECS";
const DEFAULT_NCBI_EFETCH_ENDPOINT: &str =
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi";
const NCBI_EFETCH_ENV_VAR: &str = "GENTLE_NCBI_EFETCH_URL";
const HTTP_RETRY_ATTEMPTS: usize = 4;
const HTTP_RETRY_BASE_BACKOFF_MS: u64 = 1000;
const HTTP_CONNECT_TIMEOUT_SECS: u64 = 20;
const HTTP_READ_TIMEOUT_SECS: u64 = 120;
pub(crate) const BLASTN_OUTFMT_FIELDS: &str =
    "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs";
pub(crate) const BLASTN_ALIGNED_OUTFMT_FIELDS: &str = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs qlen qseq sseq";
const PREPARE_CANCELLED_BY_CALLER: &str = "Genome preparation cancelled by caller";
const BLAST_CANCELLED_BY_CALLER: &str = "BLAST search cancelled by caller";
const ANNOTATION_PARSE_ISSUE_LIMIT: usize = 12;
const ANNOTATION_PARSE_CONTEXT_CHARS: usize = 140;
const PREPARE_ACTIVITY_STATUS_FILE: &str = ".prepare_activity.json";
const PREPARE_ACTIVITY_LOCK_FILE: &str = ".prepare_activity.lock";
const PREPARE_ACTIVITY_STALE_AFTER_MS: u128 = 6 * 60 * 60 * 1000;
const BLAST_SEQUENCE_RESOURCE_MANIFEST_FILE: &str = "blast-resource-manifest.json";
const BLAST_SEQUENCE_RESOURCE_MANIFEST_SCHEMA: &str = "gentle.blast_sequence_resource_manifest.v1";
const BLAST_SUBJECT_ANNOTATION_INDEX_FILE: &str = "blast-subject-annotations.json";
pub const BLAST_SUBJECT_ANNOTATION_INDEX_SCHEMA: &str = "gentle.blast_subject_annotation_index.v1";
const BLAST_SUBJECT_ANNOTATION_FINGERPRINT_ALGORITHM: &str = "sha1";

#[cfg(test)]
pub(crate) fn genbank_env_lock() -> &'static std::sync::Mutex<()> {
    use std::sync::{Mutex, OnceLock};
    static LOCK: OnceLock<Mutex<()>> = OnceLock::new();
    LOCK.get_or_init(|| Mutex::new(()))
}

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
enum CatalogDomain {
    Reference,
    Helper,
}

impl CatalogDomain {
    fn from_helper_mode(helper_mode: bool) -> Self {
        if helper_mode {
            Self::Helper
        } else {
            Self::Reference
        }
    }

    fn label(self) -> &'static str {
        match self {
            Self::Reference => "reference",
            Self::Helper => "helper",
        }
    }

    fn built_in_catalog_path(self) -> &'static str {
        match self {
            Self::Reference => DEFAULT_GENOME_CATALOG_PATH,
            Self::Helper => DEFAULT_HELPER_GENOME_CATALOG_PATH,
        }
    }

    fn overlay_catalog_file_name(self) -> &'static str {
        match self {
            Self::Reference => "genomes.json",
            Self::Helper => "helper_genomes.json",
        }
    }

    fn overlay_catalog_dir_name(self) -> &'static str {
        match self {
            Self::Reference => "genomes.d",
            Self::Helper => "helper_genomes.d",
        }
    }

    fn discovery_label(self) -> &'static str {
        match self {
            Self::Reference => "default reference catalog discovery",
            Self::Helper => "default helper catalog discovery",
        }
    }

    fn discovery_token(self) -> &'static str {
        match self {
            Self::Reference => DEFAULT_REFERENCE_CATALOG_DISCOVERY_TOKEN,
            Self::Helper => DEFAULT_HELPER_CATALOG_DISCOVERY_TOKEN,
        }
    }
}

#[derive(Clone, Debug)]
struct CatalogSourceCandidate {
    scope: &'static str,
    path: PathBuf,
}

fn dedup_catalog_source_candidates(
    candidates: Vec<CatalogSourceCandidate>,
) -> Vec<CatalogSourceCandidate> {
    let mut seen_paths: BTreeSet<String> = BTreeSet::new();
    let mut out = vec![];
    for candidate in candidates {
        let key = candidate.path.to_string_lossy().to_string();
        if seen_paths.insert(key) {
            out.push(candidate);
        }
    }
    out
}

/// Stable human-facing label for default catalog discovery.
pub fn default_catalog_discovery_label(helper_mode: bool) -> &'static str {
    CatalogDomain::from_helper_mode(helper_mode).discovery_label()
}

/// Stable machine token for "use the default discovery chain".
pub fn default_catalog_discovery_token(helper_mode: bool) -> &'static str {
    CatalogDomain::from_helper_mode(helper_mode).discovery_token()
}

/// Stable human-facing label for default helper semantics vocabulary discovery.
pub fn default_helper_semantics_vocabulary_discovery_label() -> &'static str {
    "default helper semantics vocabulary discovery"
}

/// List the resolved helper semantics vocabulary terms.
///
/// When `vocabulary_path` is omitted, this uses the deterministic built-in ->
/// system -> user -> project discovery chain. When supplied, `vocabulary_path`
/// may point to a single JSON vocabulary file or a directory of JSON fragments.
pub fn list_helper_construct_vocabulary_terms(
    vocabulary_path: Option<&str>,
    filter: Option<&str>,
) -> Result<Vec<HelperConstructVocabularyTerm>, String> {
    let vocabulary = if let Some(path) = vocabulary_path
        .map(str::trim)
        .filter(|value| !value.is_empty())
    {
        HelperConstructVocabularyIndex::from_explicit_path(path)?
    } else {
        HelperConstructVocabularyIndex::from_default_discovery()?
    };
    Ok(vocabulary.list_terms(filter))
}

/// Validate the effective helper semantics vocabulary without applying it.
///
/// This doctor route is intentionally read-only and provenance-heavy: it
/// reports source ordering, fragment digests, duplicate canonical terms, alias
/// collisions, malformed routine hints, and routine-family hints that appear to
/// be local extensions relative to the supplied routine family set.
pub fn doctor_helper_construct_vocabulary(
    vocabulary_path: Option<&str>,
    known_routine_families: &[String],
) -> HelperConstructVocabularyDoctorReport {
    let vocabulary_label = vocabulary_path
        .map(str::trim)
        .filter(|value| !value.is_empty())
        .map(str::to_string)
        .unwrap_or_else(|| default_helper_semantics_vocabulary_discovery_label().to_string());
    let explicit = vocabulary_path
        .map(str::trim)
        .filter(|value| !value.is_empty());
    let candidates = if let Some(path) = explicit {
        vec![CatalogSourceCandidate {
            scope: "explicit",
            path: PathBuf::from(path),
        }]
    } else {
        helper_semantics_vocabulary_discovery_candidates()
    };
    let candidates = dedup_catalog_source_candidates(candidates);
    let mut inspector = HelperConstructVocabularyDoctorInspector::new(
        vocabulary_label,
        known_routine_families,
        explicit.is_some(),
    );
    for candidate in &candidates {
        inspector.inspect_source(candidate);
    }
    inspector.finish()
}

pub(crate) fn configured_builtin_asset_root() -> PathBuf {
    std::env::var_os(BUILTIN_ASSET_ROOT_ENV)
        .filter(|value| !value.is_empty())
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")))
}

pub(crate) fn configured_system_config_root() -> PathBuf {
    std::env::var_os(SYSTEM_CONFIG_ROOT_ENV)
        .filter(|value| !value.is_empty())
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("/etc/gentle"))
}

pub(crate) fn configured_user_config_root() -> Option<PathBuf> {
    if let Some(root) = std::env::var_os("XDG_CONFIG_HOME").filter(|value| !value.is_empty()) {
        return Some(PathBuf::from(root).join("gentle"));
    }
    std::env::var_os("HOME")
        .filter(|value| !value.is_empty())
        .map(|home| PathBuf::from(home).join(".config").join("gentle"))
}

fn discover_project_root_from_cwd() -> Option<PathBuf> {
    let cwd = std::env::current_dir().ok()?;
    let mut git_root: Option<PathBuf> = None;
    let mut cargo_root: Option<PathBuf> = None;
    for ancestor in cwd.ancestors() {
        if ancestor.join(".gentle").exists() {
            return Some(ancestor.to_path_buf());
        }
        if git_root.is_none() && ancestor.join(".git").exists() {
            git_root = Some(ancestor.to_path_buf());
        }
        if cargo_root.is_none() && ancestor.join("Cargo.toml").is_file() {
            cargo_root = Some(ancestor.to_path_buf());
        }
    }
    git_root.or(cargo_root)
}

pub(crate) fn configured_project_root() -> Option<PathBuf> {
    if let Some(root) = std::env::var_os(PROJECT_ROOT_ENV).filter(|value| !value.is_empty()) {
        return Some(PathBuf::from(root));
    }
    discover_project_root_from_cwd()
}

fn catalog_discovery_candidates(domain: CatalogDomain) -> Vec<CatalogSourceCandidate> {
    let mut candidates = vec![];
    let built_in_root = configured_builtin_asset_root();
    candidates.push(CatalogSourceCandidate {
        scope: "built-in",
        path: built_in_root.join(domain.built_in_catalog_path()),
    });
    candidates.push(CatalogSourceCandidate {
        scope: "built-in",
        path: built_in_root
            .join("assets")
            .join(domain.overlay_catalog_dir_name()),
    });

    let system_root = configured_system_config_root();
    candidates.push(CatalogSourceCandidate {
        scope: "system",
        path: system_root
            .join("catalogs")
            .join(domain.overlay_catalog_file_name()),
    });
    candidates.push(CatalogSourceCandidate {
        scope: "system",
        path: system_root
            .join("catalogs")
            .join(domain.overlay_catalog_dir_name()),
    });

    if let Some(user_root) = configured_user_config_root() {
        candidates.push(CatalogSourceCandidate {
            scope: "user",
            path: user_root
                .join("catalogs")
                .join(domain.overlay_catalog_file_name()),
        });
        candidates.push(CatalogSourceCandidate {
            scope: "user",
            path: user_root
                .join("catalogs")
                .join(domain.overlay_catalog_dir_name()),
        });
    }

    if let Some(project_root) = configured_project_root() {
        candidates.push(CatalogSourceCandidate {
            scope: "project",
            path: project_root
                .join(".gentle")
                .join("catalogs")
                .join(domain.overlay_catalog_file_name()),
        });
        candidates.push(CatalogSourceCandidate {
            scope: "project",
            path: project_root
                .join(".gentle")
                .join("catalogs")
                .join(domain.overlay_catalog_dir_name()),
        });
    }

    candidates
}

fn helper_semantics_vocabulary_discovery_candidates() -> Vec<CatalogSourceCandidate> {
    let mut candidates = vec![];
    let built_in_root = configured_builtin_asset_root();
    candidates.push(CatalogSourceCandidate {
        scope: "built-in",
        path: built_in_root.join(DEFAULT_HELPER_SEMANTICS_VOCABULARY_PATH),
    });
    candidates.push(CatalogSourceCandidate {
        scope: "built-in",
        path: built_in_root
            .join("assets")
            .join("helper_semantics_vocabulary.d"),
    });

    let system_root = configured_system_config_root();
    candidates.push(CatalogSourceCandidate {
        scope: "system",
        path: system_root
            .join("catalogs")
            .join("helper_semantics_vocabulary.json"),
    });
    candidates.push(CatalogSourceCandidate {
        scope: "system",
        path: system_root
            .join("catalogs")
            .join("helper_semantics_vocabulary.d"),
    });

    if let Some(user_root) = configured_user_config_root() {
        candidates.push(CatalogSourceCandidate {
            scope: "user",
            path: user_root
                .join("catalogs")
                .join("helper_semantics_vocabulary.json"),
        });
        candidates.push(CatalogSourceCandidate {
            scope: "user",
            path: user_root
                .join("catalogs")
                .join("helper_semantics_vocabulary.d"),
        });
    }

    if let Some(project_root) = configured_project_root() {
        candidates.push(CatalogSourceCandidate {
            scope: "project",
            path: project_root
                .join(".gentle")
                .join("catalogs")
                .join("helper_semantics_vocabulary.json"),
        });
        candidates.push(CatalogSourceCandidate {
            scope: "project",
            path: project_root
                .join(".gentle")
                .join("catalogs")
                .join("helper_semantics_vocabulary.d"),
        });
    }

    candidates
}

fn discovered_helper_semantics_vocabulary_sources() -> Vec<CatalogSourceCandidate> {
    let candidates =
        dedup_catalog_source_candidates(helper_semantics_vocabulary_discovery_candidates());
    let mut existing: Vec<CatalogSourceCandidate> = vec![];
    for candidate in candidates {
        if candidate.path.exists() {
            existing.push(candidate);
        }
    }
    existing
}

fn discovered_catalog_sources(
    domain: CatalogDomain,
) -> Result<Vec<CatalogSourceCandidate>, String> {
    let candidates = catalog_discovery_candidates(domain);
    let mut seen_paths: BTreeSet<String> = BTreeSet::new();
    let mut searched: Vec<String> = vec![];
    let mut existing: Vec<CatalogSourceCandidate> = vec![];
    for candidate in candidates {
        let key = candidate.path.to_string_lossy().to_string();
        if !seen_paths.insert(key.clone()) {
            continue;
        }
        searched.push(format!("{}={}", candidate.scope, candidate.path.display()));
        if candidate.path.exists() {
            existing.push(candidate);
        }
    }
    if existing.is_empty() {
        return Err(format!(
            "Could not find any {} catalog sources for {}. Searched: {}",
            domain.label(),
            domain.discovery_label(),
            searched.join(", ")
        ));
    }
    Ok(existing)
}

fn discovery_origin_label(domain: CatalogDomain, sources: &[CatalogSourceCandidate]) -> String {
    if sources.len() == 1 {
        return sources[0].path.display().to_string();
    }
    let scopes = sources
        .iter()
        .map(|source| format!("{}={}", source.scope, source.path.display()))
        .collect::<Vec<_>>();
    format!("{} [{}]", domain.discovery_label(), scopes.join(", "))
}

/// Catalog entry describing where to fetch one genome assembly and annotation.
#[derive(Default, Deserialize, Serialize, Debug, Clone)]
pub struct GenomeCatalogEntry {
    pub ncbi_taxonomy_id: Option<u32>,
    pub description: Option<String>,
    pub summary: Option<String>,
    pub ncbi_assembly_accession: Option<String>,
    pub ncbi_assembly_name: Option<String>,
    pub genbank_accession: Option<String>,
    pub genbank_reference: Option<String>,
    pub local_variant_unpublished: Option<bool>,
    pub sequence_availability: Option<String>,
    pub redistribution_status: Option<String>,
    pub biological_safety_note: Option<String>,
    pub usable_as_empty_backbone: Option<bool>,
    pub sequence_remote: Option<String>,
    pub annotations_remote: Option<String>,
    pub sequence_local: Option<String>,
    pub annotations_local: Option<String>,
    /// Optional BLAST resource kind for sequence-only catalog entries.
    ///
    /// When set to `transcriptome_cdna`, callers can prepare this entry without
    /// inventing genome-annotation artifacts.
    #[serde(default)]
    pub blast_index_kind: Option<BlastDatabaseIndexKind>,
    /// Human-readable reference collection name, for example
    /// `Homo_sapiens.GRCh38.cdna.all`.
    #[serde(default)]
    pub reference_name: Option<String>,
    /// Provider/release identity, for example `Ensembl 116`.
    #[serde(default)]
    pub reference_release: Option<String>,
    /// Annotation release, independent of sequence collection or assembly version.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub annotation_release: Option<String>,
    /// Masking state of the authored sequence collection.
    #[serde(default)]
    pub blast_masking: Option<String>,
    #[serde(default = "default_cache_dir")]
    pub cache_dir: Option<String>,
    #[serde(default)]
    pub nucleotide_length_bp: Option<usize>,
    #[serde(default)]
    pub molecular_mass_da: Option<f64>,
    #[serde(default)]
    pub ensembl_template: Option<EnsemblCatalogTemplate>,
    #[serde(default)]
    pub aliases: Vec<String>,
    #[serde(default)]
    pub tags: Vec<String>,
    #[serde(default)]
    pub search_terms: Vec<String>,
    pub species: Option<String>,
    pub helper_kind: Option<String>,
    pub host_system: Option<String>,
    #[serde(default)]
    pub procurement: Option<CatalogProcurementInfo>,
    /// Optional exact sequence identity used to validate acquired helper vectors.
    #[serde(default)]
    pub sequence_expectation: Option<HelperVectorSequenceExpectation>,
    #[serde(default)]
    pub semantics: Option<HelperConstructSemantics>,
    #[serde(skip)]
    pub source_base_dir: Option<PathBuf>,
}

/// Search/list projection for one catalog entry.
///
/// Helper rows may also include a normalized `interpretation` projection so
/// downstream adapters can consume one shared meaning layer without reparsing
/// raw helper semantics on every route.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct GenomeCatalogListEntry {
    pub genome_id: String,
    pub description: Option<String>,
    pub summary: Option<String>,
    #[serde(default)]
    pub aliases: Vec<String>,
    #[serde(default)]
    pub tags: Vec<String>,
    #[serde(default)]
    pub search_terms: Vec<String>,
    pub species: Option<String>,
    pub helper_kind: Option<String>,
    pub host_system: Option<String>,
    pub sequence_availability: Option<String>,
    pub redistribution_status: Option<String>,
    pub biological_safety_note: Option<String>,
    pub usable_as_empty_backbone: Option<bool>,
    #[serde(default)]
    pub metadata_only_candidate: bool,
    #[serde(default)]
    pub procurement: Option<CatalogProcurementInfo>,
    #[serde(default)]
    pub sequence_expectation: Option<HelperVectorSequenceExpectation>,
    #[serde(default)]
    pub semantics: Option<HelperConstructSemantics>,
    #[serde(default)]
    pub interpretation: Option<HelperConstructInterpretation>,
}

/// Deterministic helper/vector catalog doctor report.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct HelperVectorCatalogDoctorReport {
    pub schema: String,
    pub catalog_path: String,
    pub issue_count: usize,
    #[serde(default)]
    pub issues: Vec<HelperVectorCatalogDoctorIssue>,
}

/// One deterministic helper/vector catalog issue.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct HelperVectorCatalogDoctorIssue {
    pub helper_id: String,
    pub code: String,
    pub severity: String,
    pub message: String,
    pub field: Option<String>,
}

/// Compact helper/vector card report for GUI/CLI/agent inspection.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct HelperVectorCardReport {
    pub schema: String,
    pub catalog_path: String,
    pub filter: Option<String>,
    pub card_count: usize,
    #[serde(default)]
    pub cards: Vec<HelperVectorCard>,
}

/// Pure projection of structured helper/vector catalog fields.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct HelperVectorCard {
    pub helper_id: String,
    pub description: Option<String>,
    pub summary: Option<String>,
    #[serde(default)]
    pub aliases: Vec<String>,
    #[serde(default)]
    pub tags: Vec<String>,
    pub helper_kind: Option<String>,
    pub host_system: Option<String>,
    pub sequence_availability: Option<String>,
    pub redistribution_status: Option<String>,
    pub biological_safety_note: Option<String>,
    pub usable_as_empty_backbone: Option<bool>,
    pub metadata_only_candidate: bool,
    #[serde(default)]
    pub procurement: Option<CatalogProcurementInfo>,
    #[serde(default)]
    pub sequence_expectation: Option<HelperVectorSequenceExpectation>,
    #[serde(default)]
    pub affordances: Vec<String>,
    #[serde(default)]
    pub constraints: Vec<String>,
    #[serde(default)]
    pub components: Vec<HelperConstructComponent>,
    #[serde(default)]
    pub relationships: Vec<HelperConstructRelationship>,
}

/// Ensembl-specific template metadata used to derive refreshable remote URLs.
///
/// Entries with this metadata can participate in the preview/apply Ensembl
/// catalog update flow without inventing per-entry URL rules at runtime.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct EnsemblCatalogTemplate {
    pub provider: String,
    pub collection: String,
    pub species_dir: String,
    pub file_stem: String,
    pub release: u32,
}

/// Procurement metadata for helper constructs and curated reference assets.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct CatalogProcurementInfo {
    pub vendor_name: Option<String>,
    pub catalog_number: Option<String>,
    pub order_url: Option<String>,
    pub reference_url: Option<String>,
    pub notes: Option<String>,
}

/// Catalog-owned exact identity expected for an acquired helper-vector sequence.
///
/// Expected values live in catalog data rather than vector-specific Rust code so
/// validation remains reusable and updates remain reviewable as metadata.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
#[serde(default)]
pub struct HelperVectorSequenceExpectation {
    pub schema: String,
    pub provider: String,
    pub product_name: String,
    pub catalog_number: String,
    pub accession_version: String,
    pub expected_length_bp: usize,
    pub expected_topology: String,
    #[serde(default)]
    pub required_features: Vec<HelperVectorRequiredFeatureExpectation>,
    #[serde(default)]
    pub restriction_site_equivalences: Vec<HelperVectorRestrictionSiteEquivalence>,
    #[serde(default)]
    pub provenance: Vec<HelperVectorSequenceExpectationProvenance>,
}

/// One required annotated feature used during exact helper-vector validation.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
#[serde(default)]
pub struct HelperVectorRequiredFeatureExpectation {
    pub id: String,
    #[serde(default)]
    pub feature_kinds: Vec<String>,
    #[serde(default)]
    pub qualifier_terms: Vec<String>,
    pub expected_start_1based: Option<usize>,
    pub expected_end_1based: Option<usize>,
}

/// Explicit isoschizomer note for names absent from the active enzyme catalog.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
#[serde(default)]
pub struct HelperVectorRestrictionSiteEquivalence {
    pub detected_enzyme: String,
    pub equivalent_enzyme: String,
    pub note: String,
}

/// Source assertion backing one catalog-owned exact helper-vector expectation.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
#[serde(default)]
pub struct HelperVectorSequenceExpectationProvenance {
    pub source_id: String,
    pub source_url: String,
    pub asserted_on: String,
    pub note: String,
}

/// One functional element inside a helper-construct semantic description.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructComponent {
    pub id: String,
    pub kind: String,
    pub label: Option<String>,
    pub description: Option<String>,
    #[serde(default)]
    pub tags: Vec<String>,
    #[serde(default)]
    pub attributes: HashMap<String, String>,
}

/// One typed relation between helper-construct semantic elements.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructRelationship {
    pub subject: String,
    pub predicate: String,
    pub object: String,
    pub note: Option<String>,
}

/// Optional semantic layer for helper constructs and curated helper assets.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructSemantics {
    pub schema: Option<String>,
    #[serde(default)]
    pub affordances: Vec<String>,
    #[serde(default)]
    pub constraints: Vec<String>,
    #[serde(default)]
    pub components: Vec<HelperConstructComponent>,
    #[serde(default)]
    pub relationships: Vec<HelperConstructRelationship>,
}

/// Deterministic component projection for planning/agent/helper interpretation.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructInterpretationComponent {
    pub id: String,
    pub kind: String,
    pub label: Option<String>,
    pub description: Option<String>,
    #[serde(default)]
    pub tags: Vec<String>,
    #[serde(default)]
    pub attributes: BTreeMap<String, String>,
}

/// Ontology-friendly normalized helper term derived from raw catalog semantics.
///
/// The `axis` is intentionally lightweight and stable enough for GUI/CLI/MCP/
/// ClawBio consumers to group facts without waiting for a complete external
/// ontology. `value` is normalized for matching, while `label` preserves the
/// human-facing source spelling when it differs.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructNormalizedTerm {
    pub axis: String,
    pub value: String,
    pub label: Option<String>,
    pub source: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vocabulary_label: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vocabulary_description: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vocabulary_source: Option<String>,
}

/// Direct helper-derived routine-planning hint for downstream tools.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructRoutineHint {
    pub family: String,
    pub rationale: String,
    #[serde(default)]
    pub source_terms: Vec<String>,
}

/// One catalog-extensible vocabulary term for helper-construct semantics.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructVocabularyTerm {
    pub axis: String,
    pub value: String,
    pub label: Option<String>,
    pub description: Option<String>,
    #[serde(default)]
    pub aliases: Vec<String>,
    #[serde(default)]
    pub routine_hints: Vec<HelperConstructRoutineHint>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

/// JSON fragment shape for helper-construct vocabulary overlays.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructVocabularyCatalog {
    pub schema: Option<String>,
    #[serde(default)]
    pub terms: Vec<HelperConstructVocabularyTerm>,
}

/// Read-only validation report for helper-construct vocabulary overlays.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructVocabularyDoctorReport {
    pub schema: String,
    pub vocabulary_path: String,
    pub ok: bool,
    pub source_count: usize,
    pub fragment_count: usize,
    pub term_count: usize,
    pub error_count: usize,
    pub warning_count: usize,
    pub info_count: usize,
    #[serde(default)]
    pub known_routine_families: Vec<String>,
    #[serde(default)]
    pub sources: Vec<HelperConstructVocabularyDoctorSource>,
    #[serde(default)]
    pub fragments: Vec<HelperConstructVocabularyDoctorFragment>,
    #[serde(default)]
    pub issues: Vec<HelperConstructVocabularyDoctorIssue>,
}

/// One configured vocabulary source inspected by the doctor.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructVocabularyDoctorSource {
    pub scope: String,
    pub path: String,
    pub present: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<String>,
}

/// One parsed JSON vocabulary fragment plus deterministic digest provenance.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructVocabularyDoctorFragment {
    pub scope: String,
    pub path: String,
    pub digest_sha1: String,
    pub term_count: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub schema: Option<String>,
}

/// One validation finding from the helper vocabulary doctor.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructVocabularyDoctorIssue {
    pub severity: String,
    pub code: String,
    pub message: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub value: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alias: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub routine_family: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub competing_sources: Vec<String>,
}

#[derive(Default, Debug, Clone)]
struct HelperConstructVocabularyTermOccurrence {
    source: String,
}

#[derive(Default, Debug, Clone)]
struct HelperConstructVocabularyAliasOccurrence {
    source: String,
    value: String,
}

struct HelperConstructVocabularyDoctorInspector {
    vocabulary_path: String,
    explicit_path: bool,
    known_routine_families: BTreeSet<String>,
    sources: Vec<HelperConstructVocabularyDoctorSource>,
    fragments: Vec<HelperConstructVocabularyDoctorFragment>,
    issues: Vec<HelperConstructVocabularyDoctorIssue>,
    term_occurrences: BTreeMap<(String, String), Vec<HelperConstructVocabularyTermOccurrence>>,
    alias_occurrences: BTreeMap<(String, String), Vec<HelperConstructVocabularyAliasOccurrence>>,
    term_count: usize,
}

impl HelperConstructVocabularyDoctorInspector {
    fn new(
        vocabulary_path: String,
        known_routine_families: &[String],
        explicit_path: bool,
    ) -> Self {
        let known_routine_families = known_routine_families
            .iter()
            .map(|family| HelperConstructInterpretation::normalize_semantic_token(family))
            .filter(|family| !family.is_empty())
            .collect::<BTreeSet<_>>();
        Self {
            vocabulary_path,
            explicit_path,
            known_routine_families,
            sources: vec![],
            fragments: vec![],
            issues: vec![],
            term_occurrences: BTreeMap::new(),
            alias_occurrences: BTreeMap::new(),
            term_count: 0,
        }
    }

    fn inspect_source(&mut self, candidate: &CatalogSourceCandidate) {
        let display_path = candidate.path.display().to_string();
        let metadata = match fs::metadata(&candidate.path) {
            Ok(metadata) => metadata,
            Err(err) => {
                self.sources.push(HelperConstructVocabularyDoctorSource {
                    scope: candidate.scope.to_string(),
                    path: display_path.clone(),
                    present: false,
                    kind: None,
                });
                if self.explicit_path {
                    self.push_issue(
                        "error",
                        "missing_source",
                        format!(
                            "Explicit helper semantics vocabulary source '{}' could not be read: {err}",
                            display_path
                        ),
                        Some(display_path),
                        None,
                        None,
                        None,
                        None,
                        vec![],
                    );
                }
                return;
            }
        };
        let kind = if metadata.is_dir() {
            "directory"
        } else if metadata.is_file() {
            "file"
        } else {
            "other"
        };
        self.sources.push(HelperConstructVocabularyDoctorSource {
            scope: candidate.scope.to_string(),
            path: display_path.clone(),
            present: true,
            kind: Some(kind.to_string()),
        });
        if metadata.is_dir() {
            self.inspect_directory(candidate.scope, &candidate.path, &display_path);
        } else if metadata.is_file() {
            self.inspect_file(candidate.scope, &candidate.path, &display_path);
        } else {
            self.push_issue(
                "error",
                "unsupported_source_kind",
                format!(
                    "Helper semantics vocabulary source '{}' is neither a file nor a directory",
                    display_path
                ),
                Some(display_path),
                None,
                None,
                None,
                None,
                vec![],
            );
        }
    }

    fn inspect_directory(&mut self, scope: &str, path: &Path, display_path: &str) {
        let read_dir = match fs::read_dir(path) {
            Ok(read_dir) => read_dir,
            Err(err) => {
                self.push_issue(
                    "error",
                    "unreadable_directory",
                    format!(
                        "Helper semantics vocabulary directory '{}' could not be read: {err}",
                        display_path
                    ),
                    Some(display_path.to_string()),
                    None,
                    None,
                    None,
                    None,
                    vec![],
                );
                return;
            }
        };
        let mut json_files = vec![];
        for row in read_dir {
            match row {
                Ok(row) => {
                    let path = row.path();
                    let is_json = path
                        .extension()
                        .and_then(|value| value.to_str())
                        .map(|value| value.eq_ignore_ascii_case("json"))
                        .unwrap_or(false);
                    if row.file_type().map(|value| value.is_file()).unwrap_or(false) && is_json {
                        json_files.push(path);
                    }
                }
                Err(err) => self.push_issue(
                    "error",
                    "unreadable_directory_entry",
                    format!(
                        "Could not inspect an entry in helper semantics vocabulary directory '{}': {err}",
                        display_path
                    ),
                    Some(display_path.to_string()),
                    None,
                    None,
                    None,
                    None,
                    vec![],
                ),
            }
        }
        json_files.sort();
        for file_path in json_files {
            self.inspect_file(scope, &file_path, &file_path.display().to_string());
        }
    }

    fn inspect_file(&mut self, scope: &str, path: &Path, display_path: &str) {
        let text = match fs::read_to_string(path) {
            Ok(text) => text,
            Err(err) => {
                self.push_issue(
                    "error",
                    "unreadable_file",
                    format!(
                        "Helper semantics vocabulary file '{}' could not be read: {err}",
                        display_path
                    ),
                    Some(display_path.to_string()),
                    None,
                    None,
                    None,
                    None,
                    vec![],
                );
                return;
            }
        };
        let digest_sha1 = crate::digest_utils::sha256_prefixed_str(&text);
        let parsed: HelperConstructVocabularyCatalog = match serde_json::from_str(&text) {
            Ok(parsed) => parsed,
            Err(err) => {
                self.push_issue(
                    "error",
                    "parse_error",
                    format!(
                        "Helper semantics vocabulary file '{}' could not be parsed: {err}",
                        display_path
                    ),
                    Some(display_path.to_string()),
                    None,
                    None,
                    None,
                    None,
                    vec![],
                );
                return;
            }
        };
        if parsed
            .schema
            .as_deref()
            .map(str::trim)
            .filter(|schema| schema.eq_ignore_ascii_case(HELPER_SEMANTICS_VOCABULARY_SCHEMA))
            .is_none()
        {
            self.push_issue(
                "error",
                "unsupported_schema",
                format!(
                    "Helper semantics vocabulary file '{}' uses unsupported schema '{}' (expected '{}')",
                    display_path,
                    parsed.schema.clone().unwrap_or_else(|| "-".to_string()),
                    HELPER_SEMANTICS_VOCABULARY_SCHEMA
                ),
                Some(display_path.to_string()),
                None,
                None,
                None,
                None,
                vec![],
            );
        }
        let term_count = parsed.terms.len();
        self.fragments
            .push(HelperConstructVocabularyDoctorFragment {
                scope: scope.to_string(),
                path: display_path.to_string(),
                digest_sha1,
                term_count,
                schema: parsed.schema.clone(),
            });
        for term in parsed.terms {
            self.inspect_term(term, display_path);
        }
    }

    fn inspect_term(&mut self, term: HelperConstructVocabularyTerm, display_path: &str) {
        self.term_count += 1;
        let axis = HelperConstructInterpretation::normalize_semantic_token(&term.axis);
        let value = HelperConstructInterpretation::normalize_semantic_token(&term.value);
        if axis.is_empty() || value.is_empty() {
            self.push_issue(
                "error",
                "empty_axis_or_value",
                format!(
                    "Helper semantics vocabulary file '{}' contains a term with empty axis/value",
                    display_path
                ),
                Some(display_path.to_string()),
                (!axis.is_empty()).then_some(axis.clone()),
                (!value.is_empty()).then_some(value.clone()),
                None,
                None,
                vec![],
            );
            return;
        }
        self.term_occurrences
            .entry((axis.clone(), value.clone()))
            .or_default()
            .push(HelperConstructVocabularyTermOccurrence {
                source: display_path.to_string(),
            });
        let aliases = HelperConstructVocabularyIndex::dedup_normalized_aliases(term.aliases);
        for alias in aliases {
            if alias.is_empty() || alias == value {
                continue;
            }
            self.alias_occurrences
                .entry((axis.clone(), alias))
                .or_default()
                .push(HelperConstructVocabularyAliasOccurrence {
                    source: display_path.to_string(),
                    value: value.clone(),
                });
        }
        for hint in term.routine_hints {
            self.inspect_routine_hint(hint, display_path, &axis, &value);
        }
    }

    fn inspect_routine_hint(
        &mut self,
        hint: HelperConstructRoutineHint,
        display_path: &str,
        axis: &str,
        value: &str,
    ) {
        let family = HelperConstructInterpretation::normalize_semantic_token(&hint.family);
        if family.is_empty() {
            self.push_issue(
                "error",
                "empty_routine_hint_family",
                format!(
                    "Helper semantics vocabulary term '{}:{}' in '{}' has a routine hint with empty family",
                    axis, value, display_path
                ),
                Some(display_path.to_string()),
                Some(axis.to_string()),
                Some(value.to_string()),
                None,
                None,
                vec![],
            );
        } else if !self.known_routine_families.is_empty()
            && !self.known_routine_families.contains(&family)
        {
            self.push_issue(
                "warning",
                "unknown_routine_family",
                format!(
                    "Routine hint family '{}' on helper vocabulary term '{}:{}' is not in the known routine-family catalog and will be treated as a local extension",
                    family, axis, value
                ),
                Some(display_path.to_string()),
                Some(axis.to_string()),
                Some(value.to_string()),
                None,
                Some(family.clone()),
                vec![],
            );
        }
        if hint.rationale.trim().is_empty() {
            self.push_issue(
                "warning",
                "empty_routine_hint_rationale",
                format!(
                    "Routine hint family '{}' on helper vocabulary term '{}:{}' in '{}' has empty rationale",
                    family, axis, value, display_path
                ),
                Some(display_path.to_string()),
                Some(axis.to_string()),
                Some(value.to_string()),
                None,
                (!family.is_empty()).then_some(family.clone()),
                vec![],
            );
        }
        if hint.source_terms.is_empty() {
            self.push_issue(
                "warning",
                "empty_routine_hint_source_terms",
                format!(
                    "Routine hint family '{}' on helper vocabulary term '{}:{}' in '{}' has no source_terms target",
                    family, axis, value, display_path
                ),
                Some(display_path.to_string()),
                Some(axis.to_string()),
                Some(value.to_string()),
                None,
                (!family.is_empty()).then_some(family.clone()),
                vec![],
            );
        } else if !hint
            .source_terms
            .iter()
            .any(|source_term| routine_hint_source_term_matches(source_term, axis, value))
        {
            self.push_issue(
                "warning",
                "routine_hint_source_term_mismatch",
                format!(
                    "Routine hint family '{}' on helper vocabulary term '{}:{}' in '{}' does not cite that term in source_terms",
                    family, axis, value, display_path
                ),
                Some(display_path.to_string()),
                Some(axis.to_string()),
                Some(value.to_string()),
                None,
                (!family.is_empty()).then_some(family.clone()),
                vec![],
            );
        }
    }

    fn finish(mut self) -> HelperConstructVocabularyDoctorReport {
        if self.fragments.is_empty() {
            self.push_issue(
                "warning",
                "no_vocabulary_fragments",
                "No helper semantics vocabulary JSON fragments were found".to_string(),
                None,
                None,
                None,
                None,
                None,
                vec![],
            );
        }
        self.add_duplicate_term_issues();
        self.add_alias_collision_issues();
        self.issues.sort_by(|left, right| {
            (
                issue_severity_rank(&left.severity),
                left.code.as_str(),
                left.source.as_deref().unwrap_or(""),
                left.axis.as_deref().unwrap_or(""),
                left.alias.as_deref().unwrap_or(""),
                left.value.as_deref().unwrap_or(""),
                left.routine_family.as_deref().unwrap_or(""),
                left.message.as_str(),
            )
                .cmp(&(
                    issue_severity_rank(&right.severity),
                    right.code.as_str(),
                    right.source.as_deref().unwrap_or(""),
                    right.axis.as_deref().unwrap_or(""),
                    right.alias.as_deref().unwrap_or(""),
                    right.value.as_deref().unwrap_or(""),
                    right.routine_family.as_deref().unwrap_or(""),
                    right.message.as_str(),
                ))
        });
        let error_count = self
            .issues
            .iter()
            .filter(|issue| issue.severity == "error")
            .count();
        let warning_count = self
            .issues
            .iter()
            .filter(|issue| issue.severity == "warning")
            .count();
        let info_count = self
            .issues
            .iter()
            .filter(|issue| issue.severity == "info")
            .count();
        let known_routine_families = self.known_routine_families.into_iter().collect::<Vec<_>>();
        HelperConstructVocabularyDoctorReport {
            schema: "gentle.helper_semantics_vocabulary_doctor.v1".to_string(),
            vocabulary_path: self.vocabulary_path,
            ok: error_count == 0,
            source_count: self.sources.len(),
            fragment_count: self.fragments.len(),
            term_count: self.term_count,
            error_count,
            warning_count,
            info_count,
            known_routine_families,
            sources: self.sources,
            fragments: self.fragments,
            issues: self.issues,
        }
    }

    fn add_duplicate_term_issues(&mut self) {
        let duplicates = self
            .term_occurrences
            .iter()
            .filter(|(_, occurrences)| occurrences.len() > 1)
            .map(|((axis, value), occurrences)| {
                (
                    axis.clone(),
                    value.clone(),
                    dedup_strings_preserve_order(
                        occurrences
                            .iter()
                            .map(|occurrence| occurrence.source.clone())
                            .collect::<Vec<_>>(),
                    ),
                )
            })
            .collect::<Vec<_>>();
        for (axis, value, sources) in duplicates {
            self.push_issue(
                "warning",
                "duplicate_canonical_term",
                format!(
                    "Helper semantics vocabulary term '{}:{}' appears in multiple fragments; list resolution extends aliases/routine hints and lets later sources replace label/description",
                    axis, value
                ),
                sources.last().cloned(),
                Some(axis),
                Some(value),
                None,
                None,
                sources,
            );
        }
    }

    fn add_alias_collision_issues(&mut self) {
        let collisions = self
            .alias_occurrences
            .iter()
            .filter_map(|((axis, alias), occurrences)| {
                let values = occurrences
                    .iter()
                    .map(|occurrence| occurrence.value.clone())
                    .collect::<BTreeSet<_>>();
                (values.len() > 1).then(|| {
                    let sources = occurrences
                        .iter()
                        .map(|occurrence| format!("{} -> {}", occurrence.source, occurrence.value))
                        .collect::<Vec<_>>();
                    let sources = dedup_strings_preserve_order(sources);
                    (axis.clone(), alias.clone(), sources)
                })
            })
            .collect::<Vec<_>>();
        for (axis, alias, sources) in collisions {
            self.push_issue(
                "error",
                "alias_collision",
                format!(
                    "Helper semantics vocabulary alias '{}:{}' maps to more than one canonical value",
                    axis, alias
                ),
                sources.last().cloned(),
                Some(axis),
                None,
                Some(alias),
                None,
                sources,
            );
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn push_issue(
        &mut self,
        severity: &str,
        code: &str,
        message: String,
        source: Option<String>,
        axis: Option<String>,
        value: Option<String>,
        alias: Option<String>,
        routine_family: Option<String>,
        competing_sources: Vec<String>,
    ) {
        self.issues.push(HelperConstructVocabularyDoctorIssue {
            severity: severity.to_string(),
            code: code.to_string(),
            message,
            source,
            axis,
            value,
            alias,
            routine_family,
            competing_sources,
        });
    }
}

fn issue_severity_rank(severity: &str) -> usize {
    match severity {
        "error" => 0,
        "warning" => 1,
        "info" => 2,
        _ => 3,
    }
}

fn dedup_strings_preserve_order(values: Vec<String>) -> Vec<String> {
    let mut seen = BTreeSet::new();
    let mut out = vec![];
    for value in values {
        if seen.insert(value.clone()) {
            out.push(value);
        }
    }
    out
}

fn routine_hint_source_term_matches(source_term: &str, axis: &str, value: &str) -> bool {
    let Some((source_axis, source_value)) = source_term.split_once(':') else {
        return false;
    };
    HelperConstructInterpretation::normalize_semantic_token(source_axis) == axis
        && HelperConstructInterpretation::normalize_semantic_token(source_value) == value
}

#[derive(Default, Debug, Clone)]
struct HelperConstructVocabularyIndex {
    terms: BTreeMap<(String, String), HelperConstructVocabularyTerm>,
    aliases: BTreeMap<(String, String), String>,
}

impl HelperConstructVocabularyIndex {
    fn from_default_discovery() -> Result<Self, String> {
        let sources = discovered_helper_semantics_vocabulary_sources();
        if sources.is_empty() {
            return Ok(Self::default());
        }
        Self::from_sources(&sources)
    }

    fn from_explicit_path(path: &str) -> Result<Self, String> {
        Self::from_sources(&[CatalogSourceCandidate {
            scope: "explicit",
            path: PathBuf::from(path),
        }])
    }

    fn from_sources(sources: &[CatalogSourceCandidate]) -> Result<Self, String> {
        let mut index = Self::default();
        for source in sources {
            index.merge_source(&source.path, &source.path.display().to_string())?;
        }
        index.rebuild_aliases()?;
        Ok(index)
    }

    fn merge_source(&mut self, path: &Path, display_path: &str) -> Result<(), String> {
        let metadata = fs::metadata(path).map_err(|e| {
            format!("Could not read helper semantics vocabulary '{display_path}': {e}")
        })?;
        if metadata.is_dir() {
            return self.merge_directory(path, display_path);
        }
        self.merge_file(path, display_path)
    }

    fn merge_directory(&mut self, path: &Path, display_path: &str) -> Result<(), String> {
        let read_dir = fs::read_dir(path).map_err(|e| {
            format!("Could not read helper semantics vocabulary directory '{display_path}': {e}")
        })?;
        let mut json_files: Vec<PathBuf> = vec![];
        for row in read_dir {
            let row = row.map_err(|e| {
                format!(
                    "Could not iterate helper semantics vocabulary directory '{display_path}': {e}"
                )
            })?;
            let file_type = row.file_type().map_err(|e| {
                format!(
                    "Could not inspect helper semantics vocabulary entry '{}' in '{}': {e}",
                    row.path().display(),
                    display_path
                )
            })?;
            if !file_type.is_file() {
                continue;
            }
            let file_path = row.path();
            if file_path
                .extension()
                .and_then(|value| value.to_str())
                .map(|value| value.eq_ignore_ascii_case("json"))
                .unwrap_or(false)
            {
                json_files.push(file_path);
            }
        }
        json_files.sort();
        for file_path in json_files {
            self.merge_file(&file_path, &file_path.display().to_string())?;
        }
        Ok(())
    }

    fn merge_file(&mut self, path: &Path, display_path: &str) -> Result<(), String> {
        let text = fs::read_to_string(path).map_err(|e| {
            format!("Could not read helper semantics vocabulary '{display_path}': {e}")
        })?;
        let parsed: HelperConstructVocabularyCatalog =
            serde_json::from_str(&text).map_err(|e| {
                format!("Could not parse helper semantics vocabulary '{display_path}': {e}")
            })?;
        for term in parsed.terms {
            self.merge_term(term, display_path)?;
        }
        Ok(())
    }

    fn merge_term(
        &mut self,
        mut term: HelperConstructVocabularyTerm,
        display_path: &str,
    ) -> Result<(), String> {
        let axis = HelperConstructInterpretation::normalize_semantic_token(&term.axis);
        let value = HelperConstructInterpretation::normalize_semantic_token(&term.value);
        if axis.is_empty() || value.is_empty() {
            return Err(format!(
                "Helper semantics vocabulary '{}' contains a term with empty axis/value",
                display_path
            ));
        }
        term.axis = axis.clone();
        term.value = value.clone();
        term.aliases = Self::dedup_normalized_aliases(term.aliases);
        term.routine_hints = Self::dedup_routine_hints(term.routine_hints);
        term.source = Some(display_path.to_string());

        let key = (axis, value);
        if let Some(existing) = self.terms.get_mut(&key) {
            if term.label.is_some() {
                existing.label = term.label;
            }
            if term.description.is_some() {
                existing.description = term.description;
            }
            existing.aliases.extend(term.aliases);
            existing.aliases = Self::dedup_normalized_aliases(existing.aliases.clone());
            existing.routine_hints.extend(term.routine_hints);
            existing.routine_hints = Self::dedup_routine_hints(existing.routine_hints.clone());
            existing.source = Some(display_path.to_string());
        } else {
            self.terms.insert(key, term);
        }
        Ok(())
    }

    fn rebuild_aliases(&mut self) -> Result<(), String> {
        self.aliases.clear();
        for ((axis, value), term) in &self.terms {
            for alias in &term.aliases {
                let alias = HelperConstructInterpretation::normalize_semantic_token(alias);
                if alias.is_empty() || alias == *value {
                    continue;
                }
                let alias_key = (axis.clone(), alias.clone());
                if let Some(existing) = self.aliases.get(&alias_key) {
                    if existing != value {
                        return Err(format!(
                            "Helper semantics vocabulary alias '{}:{}' maps to both '{}' and '{}'",
                            axis, alias, existing, value
                        ));
                    }
                } else {
                    self.aliases.insert(alias_key, value.clone());
                }
            }
        }
        Ok(())
    }

    fn resolve(&self, axis: &str, raw_value: &str) -> Option<&HelperConstructVocabularyTerm> {
        let axis = HelperConstructInterpretation::normalize_semantic_token(axis);
        let raw_value = HelperConstructInterpretation::normalize_semantic_token(raw_value);
        if axis.is_empty() || raw_value.is_empty() {
            return None;
        }
        let canonical = self
            .aliases
            .get(&(axis.clone(), raw_value.clone()))
            .cloned()
            .unwrap_or(raw_value);
        self.terms.get(&(axis, canonical))
    }

    fn routine_hints_for_term(&self, axis: &str, value: &str) -> Vec<HelperConstructRoutineHint> {
        self.resolve(axis, value)
            .map(|term| term.routine_hints.clone())
            .unwrap_or_default()
    }

    fn list_terms(&self, filter: Option<&str>) -> Vec<HelperConstructVocabularyTerm> {
        let mut terms = self
            .terms
            .values()
            .filter(|term| Self::term_matches_filter(term, filter))
            .cloned()
            .collect::<Vec<_>>();
        terms.sort_by(|left, right| {
            (left.axis.as_str(), left.value.as_str())
                .cmp(&(right.axis.as_str(), right.value.as_str()))
        });
        terms
    }

    fn term_matches_filter(term: &HelperConstructVocabularyTerm, filter: Option<&str>) -> bool {
        let Some(filter) = filter.map(str::trim).filter(|value| !value.is_empty()) else {
            return true;
        };
        let needle = HelperConstructInterpretation::normalize_semantic_token(filter);
        if needle.is_empty() {
            return true;
        }
        let mut values = vec![term.axis.clone(), term.value.clone()];
        if let Some(label) = term.label.as_ref() {
            values.push(label.clone());
        }
        if let Some(description) = term.description.as_ref() {
            values.push(description.clone());
        }
        if let Some(source) = term.source.as_ref() {
            values.push(source.clone());
        }
        values.extend(term.aliases.clone());
        for hint in &term.routine_hints {
            values.push(hint.family.clone());
            values.push(hint.rationale.clone());
            values.extend(hint.source_terms.clone());
        }
        values
            .into_iter()
            .map(|value| HelperConstructInterpretation::normalize_semantic_token(&value))
            .any(|value| value.contains(&needle))
    }

    fn dedup_normalized_aliases(values: Vec<String>) -> Vec<String> {
        let mut seen = BTreeSet::new();
        for value in values {
            let normalized = HelperConstructInterpretation::normalize_semantic_token(&value);
            if !normalized.is_empty() {
                seen.insert(normalized);
            }
        }
        seen.into_iter().collect()
    }

    fn dedup_routine_hints(
        values: Vec<HelperConstructRoutineHint>,
    ) -> Vec<HelperConstructRoutineHint> {
        let mut seen = BTreeSet::new();
        let mut out = vec![];
        for hint in values {
            let key = format!(
                "{}\u{1f}{}\u{1f}{}",
                hint.family,
                hint.rationale,
                hint.source_terms.join("\u{1e}")
            );
            if seen.insert(key) {
                out.push(hint);
            }
        }
        out.sort_by(|left, right| {
            (left.family.as_str(), left.rationale.as_str())
                .cmp(&(right.family.as_str(), right.rationale.as_str()))
        });
        out
    }
}

/// Engine-owned normalized helper-construct meaning record.
///
/// This sits above raw catalog metadata so GUI/CLI/MCP/ClawBio/planner routes
/// can consume one portable meaning layer instead of reparsing prose or
/// adapter-local prompts.
#[derive(Default, Deserialize, Serialize, Debug, Clone, PartialEq, Eq)]
pub struct HelperConstructInterpretation {
    pub helper_id: String,
    pub description: Option<String>,
    pub summary: Option<String>,
    #[serde(default)]
    pub aliases: Vec<String>,
    #[serde(default)]
    pub helper_kinds: Vec<String>,
    #[serde(default)]
    pub host_systems: Vec<String>,
    #[serde(default)]
    pub offered_functions: Vec<String>,
    #[serde(default)]
    pub constraints: Vec<String>,
    #[serde(default)]
    pub procurement_channels: Vec<String>,
    pub local_variant_unpublished: bool,
    #[serde(default)]
    pub normalized_terms: Vec<HelperConstructNormalizedTerm>,
    #[serde(default)]
    pub routine_hints: Vec<HelperConstructRoutineHint>,
    #[serde(default)]
    pub components: Vec<HelperConstructInterpretationComponent>,
    #[serde(default)]
    pub relationships: Vec<HelperConstructRelationship>,
}

impl HelperConstructInterpretation {
    /// Return the routine-family preferences and rationale exposed by the
    /// normalized helper record.
    pub fn routine_family_preferences(&self) -> (Vec<String>, Vec<String>) {
        let hints = if self.routine_hints.is_empty() {
            self.derive_routine_hints()
        } else {
            self.routine_hints.clone()
        };
        let families = hints
            .iter()
            .map(|hint| hint.family.clone())
            .filter(|value| !value.trim().is_empty())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let rationale = hints
            .iter()
            .map(|hint| hint.rationale.clone())
            .filter(|value| !value.trim().is_empty())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        (families, rationale)
    }

    fn derive_normalized_terms_with_vocabulary(
        &self,
        vocabulary: Option<&HelperConstructVocabularyIndex>,
    ) -> Vec<HelperConstructNormalizedTerm> {
        let mut terms: BTreeMap<(String, String, String), HelperConstructNormalizedTerm> =
            BTreeMap::new();
        for value in &self.helper_kinds {
            Self::push_normalized_term(
                &mut terms,
                "helper_kind",
                value,
                Some(value),
                "helper_kind",
                vocabulary,
            );
        }
        for value in &self.host_systems {
            Self::push_normalized_term(
                &mut terms,
                "host_system",
                value,
                Some(value),
                "host_system",
                vocabulary,
            );
        }
        for value in &self.offered_functions {
            Self::push_normalized_term(
                &mut terms,
                "offered_function",
                value,
                Some(value),
                "offered_function",
                vocabulary,
            );
        }
        for value in &self.constraints {
            Self::push_normalized_term(
                &mut terms,
                "constraint",
                value,
                Some(value),
                "constraint",
                vocabulary,
            );
        }
        for value in &self.procurement_channels {
            Self::push_normalized_term(
                &mut terms,
                "procurement_channel",
                value,
                Some(value),
                "procurement",
                vocabulary,
            );
        }
        if self.local_variant_unpublished {
            Self::push_normalized_term(
                &mut terms,
                "provenance",
                "local_variant_unpublished",
                Some("local variant unpublished"),
                "local_variant_unpublished",
                vocabulary,
            );
        }
        for component in &self.components {
            let source = format!("component:{}", component.id);
            Self::push_normalized_term(
                &mut terms,
                "component_kind",
                &component.kind,
                Some(&component.kind),
                &source,
                vocabulary,
            );
            if let Some(label) = component.label.as_deref() {
                Self::push_normalized_term(
                    &mut terms,
                    "component_label",
                    label,
                    Some(label),
                    &source,
                    vocabulary,
                );
            }
            for tag in &component.tags {
                Self::push_normalized_term(
                    &mut terms,
                    "component_tag",
                    tag,
                    Some(tag),
                    &source,
                    vocabulary,
                );
            }
            for (key, value) in &component.attributes {
                let label = format!("{key}={value}");
                Self::push_normalized_term(
                    &mut terms,
                    "component_attribute",
                    &label,
                    Some(&label),
                    &source,
                    vocabulary,
                );
            }
        }
        for relationship in &self.relationships {
            Self::push_normalized_term(
                &mut terms,
                "relationship_predicate",
                &relationship.predicate,
                Some(&relationship.predicate),
                "relationship",
                vocabulary,
            );
            let relationship_label = format!(
                "{} {} {}",
                relationship.subject, relationship.predicate, relationship.object
            );
            Self::push_normalized_term(
                &mut terms,
                "relationship",
                &relationship_label,
                Some(&relationship_label),
                "relationship",
                vocabulary,
            );
        }
        terms.into_values().collect()
    }

    fn derive_routine_hints(&self) -> Vec<HelperConstructRoutineHint> {
        self.derive_routine_hints_with_vocabulary(None)
    }

    fn derive_routine_hints_with_vocabulary(
        &self,
        vocabulary: Option<&HelperConstructVocabularyIndex>,
    ) -> Vec<HelperConstructRoutineHint> {
        let terms = if self.normalized_terms.is_empty() {
            self.derive_normalized_terms_with_vocabulary(vocabulary)
        } else {
            self.normalized_terms.clone()
        };
        let haystack = self.routine_preference_haystack();
        let term_values = terms
            .iter()
            .map(|term| format!("{}:{}", term.axis, term.value))
            .collect::<BTreeSet<_>>();
        let has_term = |axis: &str, value: &str| -> bool {
            term_values.contains(&format!(
                "{}:{}",
                axis,
                Self::normalize_semantic_token(value)
            ))
        };

        let has_insert_cloning = has_term("offered_function", "insert_cloning")
            || has_term("component_kind", "cloning_site")
            || has_term("component_tag", "insert_cloning");
        let has_in_frame_fusion_context = has_term("offered_function", "in_frame_fusion_design")
            || has_term("offered_function", "fusion_tagging")
            || has_term("offered_function", "protease_cleavage")
            || has_term("offered_function", "protease_tag_removal")
            || has_term("component_kind", "fusion_tag")
            || has_term("component_kind", "protease_site");

        let mut hints = vec![];
        if let Some(vocabulary) = vocabulary {
            for term in &terms {
                for mut hint in vocabulary.routine_hints_for_term(&term.axis, &term.value) {
                    if hint.source_terms.is_empty() {
                        hint.source_terms = vec![format!("{}:{}", term.axis, term.value)];
                    }
                    hints.push(hint);
                }
            }
        }
        if Self::haystack_contains_any(
            &haystack,
            &["gateway", "clonase", "attl", "attr", "attb", "attp"],
        ) {
            hints.push(Self::routine_hint(
                "gateway",
                "Helper interpretation mentions Gateway-specific cloning tokens, so Gateway routines stay near the top of routine ranking.",
                &["gateway"],
            ));
        }
        if Self::haystack_contains_any(
            &haystack,
            &["golden gate", "type_iis", "type iis", "type-iis"],
        ) {
            hints.push(Self::routine_hint(
                "golden_gate",
                "Helper interpretation mentions Type IIS / Golden Gate grammar, so Golden Gate routines are treated as a compatible fit.",
                &["golden_gate", "type_iis"],
            ));
        }
        if Self::haystack_contains_any(&haystack, &["gibson", "gibson assembly"]) {
            hints.push(Self::routine_hint(
                "gibson",
                "Helper interpretation explicitly mentions Gibson-style overlap assembly.",
                &["gibson"],
            ));
        }
        if Self::haystack_contains_any(&haystack, &["in-fusion", "infusion"]) {
            hints.push(Self::routine_hint(
                "infusion",
                "Helper interpretation explicitly mentions In-Fusion-style overlap assembly.",
                &["infusion"],
            ));
        }
        if Self::haystack_contains_any(&haystack, &["nebuilder", "hi-fi assembly", "hifi assembly"])
        {
            hints.push(Self::routine_hint(
                "nebuilder_hifi",
                "Helper interpretation explicitly mentions NEBuilder HiFi-style overlap assembly.",
                &["nebuilder_hifi"],
            ));
        }
        if Self::haystack_contains_any(&haystack, &["topo cloning", "topo vector"]) {
            hints.push(Self::routine_hint(
                "topo",
                "Helper interpretation mentions TOPO-style cloning semantics.",
                &["topo"],
            ));
        }
        if Self::haystack_contains_any(
            &haystack,
            &[
                "ta cloning",
                "t-overhang",
                "t overhang",
                "a-overhang",
                "a overhang",
            ],
        ) {
            hints.push(Self::routine_hint(
                "ta_gc",
                "Helper interpretation mentions TA-style overhang cloning semantics.",
                &["ta_gc"],
            ));
        }
        if has_insert_cloning
            || Self::haystack_contains_any(
                &haystack,
                &[
                    "multiple cloning site",
                    "mcs",
                    "restriction",
                    "digest",
                    "ligation",
                ],
            )
        {
            hints.push(Self::routine_hint(
                "restriction",
                "Helper interpretation exposes a cloning-site / insert-cloning context, so restriction-family subcloning stays explicitly favored.",
                &["offered_function:insert_cloning", "component_kind:cloning_site"],
            ));
        }
        if has_in_frame_fusion_context {
            for family in ["gibson", "infusion", "nebuilder_hifi"] {
                hints.push(Self::routine_hint(
                    family,
                    "Helper interpretation exposes in-frame fusion / protease-tag context, so overlap-assembly families are favored for scar-aware CDS insertion planning.",
                    &[
                        "offered_function:fusion_tagging",
                        "offered_function:protease_cleavage",
                        "component_kind:fusion_tag",
                        "component_kind:protease_site",
                    ],
                ));
            }
        }
        hints.sort_by(|left, right| {
            (left.family.as_str(), left.rationale.as_str())
                .cmp(&(right.family.as_str(), right.rationale.as_str()))
        });
        hints.dedup();
        hints
    }

    fn routine_preference_haystack(&self) -> String {
        let mut fields = vec![
            self.helper_id.as_str(),
            self.description.as_deref().unwrap_or_default(),
            self.summary.as_deref().unwrap_or_default(),
        ];
        for alias in &self.aliases {
            fields.push(alias.as_str());
        }
        for kind in &self.helper_kinds {
            fields.push(kind.as_str());
        }
        for host in &self.host_systems {
            fields.push(host.as_str());
        }
        for function in &self.offered_functions {
            fields.push(function.as_str());
        }
        for term in &self.normalized_terms {
            fields.push(term.value.as_str());
            fields.push(term.label.as_deref().unwrap_or_default());
        }
        for component in &self.components {
            fields.push(component.id.as_str());
            fields.push(component.kind.as_str());
            fields.push(component.label.as_deref().unwrap_or_default());
            fields.push(component.description.as_deref().unwrap_or_default());
            for tag in &component.tags {
                fields.push(tag.as_str());
            }
            for value in component.attributes.values() {
                fields.push(value.as_str());
            }
        }
        for relationship in &self.relationships {
            fields.push(relationship.subject.as_str());
            fields.push(relationship.predicate.as_str());
            fields.push(relationship.object.as_str());
            fields.push(relationship.note.as_deref().unwrap_or_default());
        }
        fields.join(" ").to_ascii_lowercase()
    }

    fn push_normalized_term(
        terms: &mut BTreeMap<(String, String, String), HelperConstructNormalizedTerm>,
        axis: &str,
        raw_value: &str,
        label: Option<&str>,
        source: &str,
        vocabulary: Option<&HelperConstructVocabularyIndex>,
    ) {
        let raw_normalized = Self::normalize_semantic_token(raw_value);
        let vocabulary_term =
            vocabulary.and_then(|index| index.resolve(axis, raw_normalized.as_str()));
        let value = vocabulary_term
            .map(|term| term.value.clone())
            .unwrap_or(raw_normalized);
        if value.is_empty() {
            return;
        }
        let label = label
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(str::to_string);
        let source = source.trim().to_string();
        let key = (axis.to_string(), value.clone(), source.clone());
        terms
            .entry(key)
            .or_insert_with(|| HelperConstructNormalizedTerm {
                axis: axis.to_string(),
                value,
                label,
                source,
                vocabulary_label: vocabulary_term.and_then(|term| term.label.clone()),
                vocabulary_description: vocabulary_term.and_then(|term| term.description.clone()),
                vocabulary_source: vocabulary_term.and_then(|term| term.source.clone()),
            });
    }

    fn normalize_semantic_token(raw: &str) -> String {
        let mut out = String::new();
        let mut last_was_separator = false;
        for ch in raw.trim().chars() {
            if ch.is_ascii_alphanumeric() {
                out.push(ch.to_ascii_lowercase());
                last_was_separator = false;
            } else if !last_was_separator {
                out.push('_');
                last_was_separator = true;
            }
        }
        out.trim_matches('_').to_string()
    }

    fn haystack_contains_any(haystack: &str, terms: &[&str]) -> bool {
        let lower = haystack.to_ascii_lowercase();
        terms
            .iter()
            .any(|term| lower.contains(&term.to_ascii_lowercase()))
    }

    fn routine_hint(
        family: &str,
        rationale: &str,
        source_terms: &[&str],
    ) -> HelperConstructRoutineHint {
        HelperConstructRoutineHint {
            family: family.to_string(),
            rationale: rationale.to_string(),
            source_terms: source_terms.iter().map(|value| value.to_string()).collect(),
        }
    }
}

fn default_cache_dir() -> Option<String> {
    default_cache_dir_for_domain(CatalogDomain::Reference)
}

fn default_cache_dir_for_domain(domain: CatalogDomain) -> Option<String> {
    Some(
        match domain {
            CatalogDomain::Reference => DEFAULT_GENOME_CACHE_DIR,
            CatalogDomain::Helper => DEFAULT_HELPER_GENOME_CACHE_DIR,
        }
        .to_string(),
    )
}

fn configured_cache_dir_env(key: &str) -> Option<String> {
    std::env::var(key)
        .ok()
        .map(|raw| raw.trim().to_string())
        .filter(|raw| !raw.is_empty())
}

/// Resolve the default reference-genome cache root for this process.
///
/// This stays deterministic within one process, but allows sibling worktrees
/// or CI jobs to opt into one explicitly shared prepared-cache location via
/// `GENTLE_REFERENCE_CACHE_DIR`.
pub fn configured_reference_genome_cache_dir() -> String {
    configured_cache_dir_env(REFERENCE_GENOME_CACHE_DIR_ENV)
        .unwrap_or_else(|| DEFAULT_GENOME_CACHE_DIR.to_string())
}

/// Resolve the default helper-genome cache root for this process.
///
/// `GENTLE_HELPER_CACHE_DIR` can point multiple worktrees at one shared helper
/// cache without editing catalog JSON.
pub fn configured_helper_genome_cache_dir() -> String {
    configured_cache_dir_env(HELPER_GENOME_CACHE_DIR_ENV)
        .unwrap_or_else(|| DEFAULT_HELPER_GENOME_CACHE_DIR.to_string())
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct GenomeInstallManifest {
    genome_id: String,
    sequence_source: String,
    annotation_source: String,
    #[serde(default)]
    sequence_source_type: Option<String>,
    #[serde(default)]
    annotation_source_type: Option<String>,
    #[serde(default)]
    sequence_sha1: Option<String>,
    #[serde(default)]
    annotation_sha1: Option<String>,
    sequence_path: String,
    annotation_path: String,
    fasta_index_path: String,
    gene_index_path: Option<String>,
    /// Written only for an index built from this installation's annotation.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    gene_index_sha256: Option<String>,
    #[serde(default)]
    transcript_index_path: Option<String>,
    #[serde(default)]
    blast_db_prefix: Option<String>,
    #[serde(default)]
    blast_index_executable: Option<String>,
    #[serde(default)]
    blast_indexed_at_unix_ms: Option<u128>,
    #[serde(default)]
    blast_index_kind: BlastDatabaseIndexKind,
    #[serde(default)]
    blast_masking: Option<String>,
    installed_at_unix_ms: u128,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct BlastSequenceResourceManifest {
    schema: String,
    resource_id: String,
    sequence_source: String,
    #[serde(default)]
    sequence_source_type: Option<String>,
    #[serde(default)]
    sequence_sha1: Option<String>,
    sequence_path: String,
    blast_db_prefix: String,
    #[serde(default)]
    blast_index_executable: Option<String>,
    #[serde(default)]
    blast_indexed_at_unix_ms: Option<u128>,
    #[serde(default)]
    blast_content_fingerprint: Option<String>,
    #[serde(default)]
    blast_fingerprint_algorithm: Option<String>,
    index_kind: BlastDatabaseIndexKind,
    masking: String,
    #[serde(default)]
    reference_name: Option<String>,
    #[serde(default)]
    reference_release: Option<String>,
    #[serde(default)]
    subject_annotation_index_path: Option<String>,
    #[serde(default)]
    subject_annotation_index_sha1: Option<String>,
    installed_at_unix_ms: u128,
}

/// Result of preparing or importing one sequence-only BLAST resource.
///
/// Unlike [`PrepareGenomeReport`], this deliberately has no annotation, FASTA
/// index, or gene-index fields. A whole-cDNA database is a searchable sequence
/// collection rather than a genomic annotation install.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrepareBlastSequenceResourceReport {
    pub schema: String,
    pub resource_id: String,
    pub reused_existing: bool,
    pub sequence_source: String,
    pub sequence_source_type: String,
    pub sequence_path: String,
    pub sequence_sha1: Option<String>,
    pub blast_db_prefix: String,
    pub blast_index_ready: bool,
    pub index_kind: BlastDatabaseIndexKind,
    pub masking: String,
    pub reference_name: Option<String>,
    pub reference_release: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subject_annotation_index_path: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subject_annotation_index_sha1: Option<String>,
    pub inspection: BlastDatabaseInspectionReport,
    #[serde(default)]
    pub warnings: Vec<String>,
}

/// Checks binding an already-built BLAST database to corrected resource
/// metadata without claiming more than the selected verification can prove.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlastResourceAdoptionVerification {
    pub database_content_verified: bool,
    pub database_content_fingerprint: String,
    pub database_fingerprint_algorithm: String,
    pub prepared_sequence_verified: bool,
    pub prepared_sequence_sha1: String,
    /// `attested` unless the optional accession/length comparison was run and
    /// matched every prepared FASTA record to the BLAST database.
    pub source_to_database_link_status: String,
    pub source_to_database_link_method: String,
}

/// Result of non-destructively adopting one existing sequence-only BLAST DB.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlastResourceAdoptionReport {
    pub schema: String,
    pub resource_id: String,
    pub sequence_source: String,
    pub sequence_source_type: String,
    pub sequence_path: String,
    pub blast_db_prefix: String,
    pub index_kind: BlastDatabaseIndexKind,
    pub masking: String,
    pub reference_name: String,
    pub reference_release: String,
    pub manifest_path: String,
    pub legacy_manifest_preserved: bool,
    pub subject_annotation_index_path: String,
    pub subject_annotation_index_sha1: String,
    pub verification: BlastResourceAdoptionVerification,
    pub inspection: BlastDatabaseInspectionReport,
    #[serde(default)]
    pub warnings: Vec<String>,
}

/// Summary of one prepare/reuse/reindex genome-install run.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrepareGenomeReport {
    pub genome_id: String,
    #[serde(default = "default_prepare_lifecycle_ready")]
    pub lifecycle_status: String,
    pub reused_existing: bool,
    #[serde(default)]
    pub reused_existing_activity: bool,
    pub sequence_path: String,
    pub annotation_path: String,
    pub fasta_index_path: String,
    pub sequence_source: Option<String>,
    pub annotation_source: Option<String>,
    pub sequence_source_type: Option<String>,
    pub annotation_source_type: Option<String>,
    pub blast_db_prefix: Option<String>,
    pub blast_index_ready: bool,
    pub blast_index_executable: Option<String>,
    #[serde(default)]
    pub cached_contig_count: usize,
    #[serde(default)]
    pub cached_total_span_bp: u64,
    #[serde(default)]
    pub cached_longest_contig: Option<String>,
    #[serde(default)]
    pub cached_longest_contig_bp: Option<u64>,
    #[serde(default)]
    pub cached_contig_preview: Vec<String>,
    #[serde(default)]
    pub warnings: Vec<String>,
    #[serde(default)]
    pub annotation_parse_report: Option<AnnotationParseReport>,
    #[serde(default)]
    pub current_activity: Option<PrepareGenomeActivityStatus>,
}

/// One planned or applied Ensembl-catalog rewrite.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EnsemblCatalogUpdatePlanItem {
    pub template_key: String,
    pub source_genome_id: String,
    pub target_genome_id: String,
    pub collection: String,
    pub old_release: u32,
    pub new_release: u32,
    pub action: String,
    pub old_sequence_remote: String,
    pub new_sequence_remote: String,
    pub old_annotations_remote: String,
    pub new_annotations_remote: String,
}

/// Non-mutating preview of Ensembl-catalog updates.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EnsemblCatalogUpdatePreview {
    pub catalog_path: String,
    pub writable_catalog: bool,
    #[serde(default)]
    pub collection_latest_releases: HashMap<String, u32>,
    #[serde(default)]
    pub updates: Vec<EnsemblCatalogUpdatePlanItem>,
    #[serde(default)]
    pub unchanged_entries: Vec<String>,
    #[serde(default)]
    pub skipped_entries: Vec<String>,
    #[serde(default)]
    pub warnings: Vec<String>,
}

/// Result of writing an updated Ensembl-backed catalog JSON file.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct EnsemblCatalogUpdateReport {
    pub catalog_path: String,
    pub output_catalog_path: String,
    pub wrote_catalog: bool,
    #[serde(default)]
    pub collection_latest_releases: HashMap<String, u32>,
    #[serde(default)]
    pub updates: Vec<EnsemblCatalogUpdatePlanItem>,
    #[serde(default)]
    pub unchanged_entries: Vec<String>,
    #[serde(default)]
    pub skipped_entries: Vec<String>,
    #[serde(default)]
    pub warnings: Vec<String>,
}

/// One Ensembl-discovered species directory that looks installable.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct EnsemblInstallableGenomeCandidate {
    pub collection: String,
    pub species_dir: String,
    pub display_name: String,
    pub latest_release: u32,
    pub current_fasta_listing_url: String,
    pub current_gtf_listing_url: String,
}

/// Non-mutating report of genomes that Ensembl currently appears to expose.
#[derive(Debug, Clone, Serialize, Deserialize, Default, PartialEq, Eq)]
pub struct EnsemblInstallableGenomeCatalog {
    pub collection_filter: String,
    pub availability_basis: String,
    #[serde(default)]
    pub collection_latest_releases: HashMap<String, u32>,
    #[serde(default)]
    pub candidates: Vec<EnsemblInstallableGenomeCandidate>,
    #[serde(default)]
    pub warnings: Vec<String>,
}

/// Preview of promoting one current Ensembl candidate into a local catalog.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct EnsemblQuickInstallPreview {
    pub collection: String,
    pub species_dir: String,
    pub display_name: String,
    pub file_stem: String,
    pub release: u32,
    pub genome_id: String,
    pub catalog_origin_label: String,
    pub output_catalog_path: String,
    pub catalog_write_mode: String,
    pub catalog_entry_action: String,
    pub sequence_remote: String,
    pub annotations_remote: String,
    #[serde(default)]
    pub warnings: Vec<String>,
}

/// Result of writing one Ensembl candidate into a local catalog.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct EnsemblQuickInstallCatalogWriteReport {
    pub preview: EnsemblQuickInstallPreview,
    pub wrote_catalog: bool,
}

/// Result of writing and then preparing one Ensembl candidate.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EnsemblQuickInstallReport {
    pub preview: EnsemblQuickInstallPreview,
    pub wrote_catalog: bool,
    pub prepare_report: PrepareGenomeReport,
}

/// Result of deleting one prepared install directory from a cache root.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PreparedGenomeRemovalReport {
    pub genome_id: String,
    pub cache_dir: String,
    pub install_dir: String,
    pub removed: bool,
}

/// Stable artifact-group categories used by prepared-cache inspection and cleanup.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PreparedCacheArtifactGroup {
    CachedSources,
    DerivedIndexes,
    BlastDb,
}

impl PreparedCacheArtifactGroup {
    pub fn label(self) -> &'static str {
        match self {
            Self::CachedSources => "cached_sources",
            Self::DerivedIndexes => "derived_indexes",
            Self::BlastDb => "blast_db",
        }
    }
}

/// Inspection classification for entries discovered under a prepared-cache root.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PreparedCacheEntryKind {
    PreparedInstall,
    OrphanedRemnant,
}

impl PreparedCacheEntryKind {
    pub fn label(self) -> &'static str {
        match self {
            Self::PreparedInstall => "prepared_install",
            Self::OrphanedRemnant => "orphaned_remnant",
        }
    }
}

/// Size/count summary for one artifact-group bucket in a prepared-cache entry.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PreparedCacheArtifactStat {
    pub group: PreparedCacheArtifactGroup,
    pub total_size_bytes: u64,
    pub file_count: usize,
}

/// One discovered prepared-cache entry under a selected cache root.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PreparedCacheInspectionEntry {
    pub entry_id: String,
    pub classification: PreparedCacheEntryKind,
    pub cache_root: String,
    pub path: String,
    #[serde(default)]
    pub artifact_stats: Vec<PreparedCacheArtifactStat>,
    pub total_size_bytes: u64,
    pub file_count: usize,
}

impl PreparedCacheInspectionEntry {
    /// Return whether this entry contains at least one artifact in `group`.
    pub fn has_group(&self, group: PreparedCacheArtifactGroup) -> bool {
        self.artifact_stats.iter().any(|stat| stat.group == group)
    }

    /// Return the total bytes attributed to one artifact group.
    pub fn group_bytes(&self, group: PreparedCacheArtifactGroup) -> u64 {
        self.artifact_stats
            .iter()
            .find(|stat| stat.group == group)
            .map(|stat| stat.total_size_bytes)
            .unwrap_or(0)
    }

    /// Return the total file count attributed to one artifact group.
    pub fn group_file_count(&self, group: PreparedCacheArtifactGroup) -> usize {
        self.artifact_stats
            .iter()
            .find(|stat| stat.group == group)
            .map(|stat| stat.file_count)
            .unwrap_or(0)
    }
}

/// Inspection report for one or more prepared-cache roots.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PreparedCacheInspectionReport {
    pub schema: String,
    #[serde(default)]
    pub cache_roots: Vec<String>,
    #[serde(default)]
    pub entries: Vec<PreparedCacheInspectionEntry>,
    pub entry_count: usize,
    pub total_size_bytes: u64,
    pub total_file_count: usize,
}

/// Per-entry cleanup result for prepared-cache cleanup.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PreparedCacheCleanupItemReport {
    pub entry_id: String,
    pub classification: PreparedCacheEntryKind,
    pub cache_root: String,
    pub path: String,
    pub removed: bool,
    #[serde(default)]
    pub removed_artifact_groups: Vec<PreparedCacheArtifactGroup>,
    pub removed_bytes: u64,
    pub removed_file_count: usize,
    pub skipped_reason: Option<String>,
}

/// Cleanup report for prepared-cache cleanup.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PreparedCacheCleanupReport {
    pub schema: String,
    pub mode: PreparedCacheCleanupMode,
    #[serde(default)]
    pub cache_roots: Vec<String>,
    #[serde(default)]
    pub selected_prepared_ids: Vec<String>,
    #[serde(default)]
    pub selected_prepared_paths: Vec<String>,
    pub include_orphaned_remnants: bool,
    #[serde(default)]
    pub results: Vec<PreparedCacheCleanupItemReport>,
    pub entry_count: usize,
    pub removed_item_count: usize,
    pub removed_bytes: u64,
    pub removed_file_count: usize,
}

/// Result of removing one entry from a JSON-backed genome catalog.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenomeCatalogEntryRemovalReport {
    pub genome_id: String,
    pub catalog_path: String,
    pub output_catalog_path: String,
    pub removed: bool,
}

/// Result of probing one external executable needed for BLAST workflows.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct ExternalBinaryPreflightProbe {
    pub tool: String,
    pub env_var: String,
    pub executable: String,
    pub resolved_path: Option<String>,
    pub found: bool,
    pub version_probe_ok: bool,
    pub status_code: Option<i32>,
    pub version: Option<String>,
    pub detail: Option<String>,
    pub error: Option<String>,
}

/// Combined preflight snapshot for `blastn` and `makeblastdb`.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct BlastExternalBinaryPreflightReport {
    pub schema: String,
    pub blastn: ExternalBinaryPreflightProbe,
    pub makeblastdb: ExternalBinaryPreflightProbe,
}

/// Probe the currently configured BLAST-related executables.
///
/// This is a non-mutating setup diagnostic intended for GUI/CLI preflight
/// checks before a real BLAST workflow is attempted.
pub fn blast_external_binary_preflight_report() -> BlastExternalBinaryPreflightReport {
    blast_external_binary_preflight_report_with_executables(
        resolve_tool_executable(BLASTN_ENV_BIN, DEFAULT_BLASTN_BIN),
        resolve_tool_executable(MAKEBLASTDB_ENV_BIN, DEFAULT_MAKEBLASTDB_BIN),
    )
}

/// Worker-only bounded, cancellable preflight for an admitted BLAST job.
pub(crate) fn blast_external_binary_preflight_report_with_cancel(
    should_cancel: &mut dyn FnMut() -> bool,
) -> BlastExternalBinaryPreflightReport {
    let mut probe = |env_var: &str, name: &str, default: &str| {
        let executable = resolve_tool_executable(env_var, default);
        let mut report = ExternalBinaryPreflightProbe {
            tool: name.into(),
            env_var: env_var.into(),
            executable: executable.clone(),
            resolved_path: resolve_executable_path(&executable),
            ..Default::default()
        };
        let mut command = Command::new(&executable);
        command.arg("-version");
        match bounded_command_output_with_cancel(
            &mut command,
            name,
            Duration::from_secs(5),
            should_cancel,
        ) {
            Ok(output) => {
                report.found = true;
                report.status_code = output.status.code();
                report.version_probe_ok = output.status.success();
                let line = first_non_empty_output_line(
                    &String::from_utf8_lossy(&output.stdout),
                    &String::from_utf8_lossy(&output.stderr),
                );
                if line != "no output" {
                    report.version = Some(line.clone());
                }
                if !report.version_probe_ok {
                    report.detail = Some(line);
                }
            }
            Err(error) => {
                report.found = report.resolved_path.is_some();
                report.error = Some(error);
            }
        }
        report
    };
    BlastExternalBinaryPreflightReport {
        schema: "gentle.blast_external_binary_preflight.v1".into(),
        blastn: probe(BLASTN_ENV_BIN, "blastn", DEFAULT_BLASTN_BIN),
        makeblastdb: probe(MAKEBLASTDB_ENV_BIN, "makeblastdb", DEFAULT_MAKEBLASTDB_BIN),
    }
}

fn blast_external_binary_preflight_report_with_executables(
    blastn_executable: String,
    makeblastdb_executable: String,
) -> BlastExternalBinaryPreflightReport {
    BlastExternalBinaryPreflightReport {
        schema: "gentle.blast_external_binary_preflight.v1".to_string(),
        blastn: probe_external_binary(BLASTN_ENV_BIN, "blastn", blastn_executable, &["-version"]),
        makeblastdb: probe_external_binary(
            MAKEBLASTDB_ENV_BIN,
            "makeblastdb",
            makeblastdb_executable,
            &["-version"],
        ),
    }
}

/// Inspection view over one prepared genome install on disk.
/// Inspection view over one prepared genome install on disk.
///
/// This complements `PrepareGenomeReport` by reporting current manifest/file
/// readiness and cached contig summary information for an already materialized
/// install.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PreparedGenomeInspection {
    pub genome_id: String,
    pub install_dir: String,
    pub manifest_path: String,
    pub sequence_source_type: String,
    pub annotation_source_type: String,
    pub sequence_source: String,
    pub annotation_source: String,
    pub sequence_path: String,
    pub annotation_path: String,
    pub fasta_index_path: String,
    pub gene_index_path: String,
    pub transcript_index_path: Option<String>,
    pub blast_db_prefix: Option<String>,
    pub blast_index_ready: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blast_database: Option<BlastDatabaseInspectionReport>,
    pub sequence_sha1: Option<String>,
    pub annotation_sha1: Option<String>,
    pub sequence_present: bool,
    pub annotation_present: bool,
    pub fasta_index_ready: bool,
    pub gene_index_ready: bool,
    pub transcript_index_ready: bool,
    pub total_size_bytes: u64,
    pub installed_at_unix_ms: u128,
    #[serde(default)]
    pub cached_contig_count: usize,
    #[serde(default)]
    pub cached_total_span_bp: u64,
    #[serde(default)]
    pub cached_longest_contig: Option<String>,
    #[serde(default)]
    pub cached_longest_contig_bp: Option<u64>,
    #[serde(default)]
    pub cached_contig_preview: Vec<String>,
}

/// Biological sequence collection represented by one local BLAST database.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, Default, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum BlastDatabaseIndexKind {
    /// Contiguous genomic DNA, including primary and auxiliary contigs.
    #[default]
    GenomicDna,
    /// Spliced transcript or cDNA sequence collection.
    TranscriptomeCdna,
}

impl BlastDatabaseIndexKind {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::GenomicDna => "genomic_dna",
            Self::TranscriptomeCdna => "transcriptome_cdna",
        }
    }
}

/// Provenance of descriptive identity attached to one prepared BLAST subject.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, Default, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
pub enum BlastSubjectAnnotationSource {
    EnsemblFastaDefline,
    GenbankRecord,
    GtfAnnotation,
    #[default]
    Unavailable,
}

impl BlastSubjectAnnotationSource {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::EnsemblFastaDefline => "ensembl_fasta_defline",
            Self::GenbankRecord => "genbank_record",
            Self::GtfAnnotation => "gtf_annotation",
            Self::Unavailable => "unavailable",
        }
    }
}

/// Descriptive identity parsed once from a prepared BLAST subject collection.
///
/// These fields never participate in primer intended-product matching. The
/// versioned transcript subject remains the authoritative matching identity.
#[derive(Debug, Clone, Serialize, Deserialize, Default, PartialEq, Eq)]
#[serde(default)]
pub struct BlastSubjectAnnotation {
    /// Full subject identifier observed in the source record.
    pub record_id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub transcript_stable_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub transcript_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gene_stable_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gene_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gene_symbol: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gene_biotype: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub transcript_biotype: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub db_xrefs: Vec<String>,
    pub annotation_source: BlastSubjectAnnotationSource,
}

/// Prepared, fingerprint-bound subject annotations for one sequence resource.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct BlastSubjectAnnotationIndex {
    pub schema: String,
    pub resource_id: String,
    pub sequence_sha1: String,
    #[serde(default)]
    pub records: Vec<BlastSubjectAnnotation>,
}

/// Current, executable-backed identity and readiness of one BLAST database.
fn default_blast_subject_annotation_status() -> String {
    "unavailable".to_string()
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct BlastDatabaseInspectionReport {
    pub schema: String,
    pub index_kind: BlastDatabaseIndexKind,
    pub source_genome_id: String,
    pub source_assembly: Option<String>,
    pub source_release: Option<String>,
    pub masking: String,
    pub prefix: String,
    pub blast_database_version: Option<String>,
    pub sequence_count: Option<u64>,
    pub total_bases: Option<u64>,
    pub tool_executable: String,
    pub tool_version: Option<String>,
    pub content_fingerprint: Option<String>,
    pub fingerprint_algorithm: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subject_annotation_index_path: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subject_annotation_fingerprint: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subject_annotation_fingerprint_algorithm: Option<String>,
    #[serde(default)]
    pub subject_annotation_record_count: usize,
    #[serde(default)]
    pub subject_annotation_annotated_count: usize,
    #[serde(default)]
    pub subject_annotation_source_counts: BTreeMap<String, usize>,
    #[serde(default = "default_blast_subject_annotation_status")]
    pub subject_annotation_status: String,
    pub validation_status: String,
    pub index_files_present: bool,
    pub blastdbcmd_reachable: bool,
    pub status_code: Option<i32>,
    #[serde(default)]
    pub compatible_operations: Vec<String>,
    #[serde(default)]
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone, Default)]
struct PreparedSequenceCacheSummary {
    contig_count: usize,
    total_span_bp: u64,
    longest_contig: Option<String>,
    longest_contig_bp: Option<u64>,
    contig_preview: Vec<String>,
}

#[derive(Debug, Clone)]
struct PrepareGenomeExpectedPaths {
    sequence_path: PathBuf,
    annotation_path: PathBuf,
    fasta_index_path: PathBuf,
    blast_prefix_path: PathBuf,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PrepareGenomeMode {
    PrepareOrReuse,
    ReindexCachedFiles,
    RefreshFromSources,
}

impl PrepareGenomeMode {
    fn label(self) -> &'static str {
        match self {
            Self::PrepareOrReuse => "prepare_or_reuse",
            Self::ReindexCachedFiles => "reindex_cached_files",
            Self::RefreshFromSources => "refresh_from_sources",
        }
    }
}

/// Stable conceptual prepare/reindex step identifiers shared with adapters.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PrepareGenomeStepId {
    ResetIndexes,
    Sequence,
    Annotation,
    FastaIndex,
    GeneIndex,
    TranscriptIndex,
    BlastIndex,
}

impl PrepareGenomeStepId {
    pub fn label(self) -> &'static str {
        match self {
            Self::ResetIndexes => "Reset Cached Indexes",
            Self::Sequence => "Sequence",
            Self::Annotation => "Annotation",
            Self::FastaIndex => "FASTA Index",
            Self::GeneIndex => "Gene Index",
            Self::TranscriptIndex => "Transcript Index",
            Self::BlastIndex => "BLAST Index",
        }
    }
}

/// Ordered conceptual plan for prepare/reindex/refresh UI flows.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrepareGenomePlan {
    pub genome_id: String,
    pub steps: Vec<PrepareGenomePlanStep>,
}

/// One conceptual step in a genome prepare plan.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrepareGenomePlanStep {
    pub step_id: PrepareGenomeStepId,
    pub label: String,
    pub operation_summary: String,
    pub determinate_hint: bool,
}

/// Result of resolving a requested genome id to a prepared install.
///
/// When the exact requested id is not prepared, a compatible prepared assembly
/// can be selected deterministically if and only if there is a unique match.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PreparedGenomeResolution {
    pub requested_genome_id: String,
    pub resolved_genome_id: String,
    pub fallback_warning: Option<String>,
}

/// Policy controlling how prepared-genome compatibility fallback is handled.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[derive(Default)]
pub enum PreparedGenomeFallbackPolicy {
    /// Require exact prepared genome id (no compatibility fallback).
    Off,
    /// Auto-fallback only when exactly one compatible prepared entry exists.
    #[default]
    SingleCompatible,
    /// Never auto-fallback; require explicit user/tool choice from options.
    AlwaysExplicit,
}

/// Inspection payload used by GUI/CLI preflight for prepared-genome selection.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PreparedGenomeCompatibilityInspection {
    pub requested_genome_id: String,
    pub requested_catalog_key: String,
    pub requested_family: Option<String>,
    pub exact_prepared: bool,
    pub compatible_prepared_options: Vec<String>,
}

/// One parsed BLAST tabular hit against a prepared genome database.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlastHit {
    pub subject_id: String,
    pub identity_percent: f64,
    pub alignment_length: usize,
    pub mismatches: usize,
    pub gap_opens: usize,
    pub query_start: usize,
    pub query_end: usize,
    pub subject_start: usize,
    pub subject_end: usize,
    pub evalue: f64,
    pub bit_score: f64,
    pub query_coverage_percent: Option<f64>,
    /// Query length and aligned strings are requested for new searches so
    /// primer specificity can assess complete HSPs without refetching each
    /// subject window. Legacy 13-column outputs leave these fields absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub query_length: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aligned_query: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aligned_subject: Option<String>,
}

/// Complete BLAST run report, including invocation context and warnings.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenomeBlastReport {
    pub genome_id: String,
    pub query_length: usize,
    pub max_hits: usize,
    pub task: String,
    pub blastn_executable: String,
    pub blast_db_prefix: String,
    pub command: Vec<String>,
    pub hit_count: usize,
    pub hits: Vec<BlastHit>,
    #[serde(default)]
    pub warnings: Vec<String>,
    pub stderr: String,
    #[serde(default)]
    pub options_override_json: Option<serde_json::Value>,
    #[serde(default)]
    pub effective_options_json: Option<serde_json::Value>,
}

fn default_prepare_lifecycle_ready() -> String {
    "ready".to_string()
}

/// Cooperative progress event emitted during prepare/reindex/reinstall runs.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrepareGenomeProgress {
    pub genome_id: String,
    pub phase: String,
    pub item: String,
    pub bytes_done: u64,
    pub bytes_total: Option<u64>,
    pub percent: Option<f64>,
    #[serde(default)]
    pub step_id: Option<PrepareGenomeStepId>,
    #[serde(default)]
    pub step_label: Option<String>,
}

/// Best-effort persisted status for one active or recently failed prepare run.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct PrepareGenomeActivityStatus {
    pub genome_id: String,
    pub status_path: String,
    #[serde(default)]
    pub lock_path: Option<String>,
    pub lifecycle_status: String,
    pub prepare_mode: String,
    pub phase: Option<String>,
    pub item: Option<String>,
    #[serde(default)]
    pub bytes_done: u64,
    pub bytes_total: Option<u64>,
    pub percent: Option<f64>,
    #[serde(default)]
    pub step_id: Option<PrepareGenomeStepId>,
    pub step_label: Option<String>,
    pub started_at_unix_ms: u128,
    pub updated_at_unix_ms: u128,
    pub finished_at_unix_ms: Option<u128>,
    pub last_error: Option<String>,
    #[serde(default)]
    pub owner_pid: Option<u32>,
}

/// One representative malformed/skipped annotation line.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct AnnotationParseIssue {
    pub line: usize,
    pub reason: String,
    pub context: String,
}

/// Bounded summary of annotation parsing quality for one source file.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct AnnotationParseReport {
    pub path: String,
    pub source_format: String,
    pub total_lines: usize,
    pub parsed_gene_records: usize,
    pub skipped_lines: usize,
    pub malformed_lines: usize,
    #[serde(default)]
    pub issue_examples: Vec<AnnotationParseIssue>,
    pub truncated_issue_count: usize,
}

/// Normalized gene-like record used by prepared annotation indexes.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenomeGeneRecord {
    pub chromosome: String,
    pub start_1based: usize,
    pub end_1based: usize,
    pub strand: Option<char>,
    pub gene_id: Option<String>,
    pub gene_name: Option<String>,
    pub biotype: Option<String>,
}

/// Normalized transcript/exon record derived from prepared annotations.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenomeTranscriptRecord {
    pub chromosome: String,
    pub transcript_id: String,
    pub gene_id: Option<String>,
    pub gene_name: Option<String>,
    pub strand: Option<char>,
    pub transcript_start_1based: usize,
    pub transcript_end_1based: usize,
    pub exons_1based: Vec<(usize, usize)>,
    #[serde(default)]
    pub cds_1based: Vec<(usize, usize)>,
}

#[derive(Debug, Clone, Default)]
struct TranscriptAccum {
    chromosome: String,
    transcript_id: String,
    gene_id: Option<String>,
    gene_name: Option<String>,
    strand: Option<char>,
    transcript_start_1based: Option<usize>,
    transcript_end_1based: Option<usize>,
    exons_1based: Vec<(usize, usize)>,
    cds_1based: Vec<(usize, usize)>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenomeChromosomeRecord {
    pub chromosome: String,
    pub length_bp: usize,
}

/// Resolved sequence/annotation source plan for one catalog entry.
///
/// This is useful for preflight UIs and shell commands that want to explain
/// where files will come from before preparation starts.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenomeSourcePlan {
    pub sequence_source: String,
    pub annotation_source: String,
    pub sequence_source_type: String,
    pub annotation_source_type: String,
    #[serde(default)]
    pub nucleotide_length_bp: Option<usize>,
    #[serde(default)]
    pub molecular_mass_da: Option<f64>,
    #[serde(default)]
    pub molecular_mass_source: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SourceType {
    Local,
    NcbiAssembly,
    GenbankAccession,
    RemoteHttp,
}

#[derive(Debug, Clone)]
struct SourceResolution {
    source: String,
    source_type: SourceType,
}

#[derive(Debug, Clone)]
struct FastaIndexEntry {
    length: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

#[derive(Debug, Clone, Default)]
struct BlastIndexOutcome {
    ready: bool,
    executable: Option<String>,
    warnings: Vec<String>,
}

/// In-memory view of one validated genome catalog.
///
/// The catalog owns entry lookup, source planning, preparation/indexing, and
/// prepared-install inspection helpers so adapters can stay declarative.
#[derive(Debug, Clone, Default)]
pub struct GenomeCatalog {
    entries: HashMap<String, GenomeCatalogEntry>,
    catalog_base_dir: PathBuf,
    catalog_path: Option<PathBuf>,
    catalog_origin_label: String,
    helper_semantics_vocabulary: HelperConstructVocabularyIndex,
}

impl GenomeCatalog {
    /// Load and validate one explicit genome catalog file or fragment directory.
    ///
    /// Validation enforces source consistency rules (local/remote/assembly/
    /// accession combinations) so downstream preparation logic can stay strict.
    pub fn from_json_file(path: &str) -> Result<Self, String> {
        Self::from_sources(
            &[CatalogSourceCandidate {
                scope: "explicit",
                path: PathBuf::from(path),
            }],
            path.to_string(),
        )
    }

    /// Load the default catalog discovery chain for reference or helper assets.
    ///
    /// Discovery order is additive and deterministic:
    /// built-in file, built-in fragments, system overlays, user overlays,
    /// project overlays. Duplicate ids still fail fast until explicit
    /// replacement/extension semantics exist.
    pub fn from_default_discovery(helper_mode: bool) -> Result<Self, String> {
        let domain = CatalogDomain::from_helper_mode(helper_mode);
        let sources = discovered_catalog_sources(domain)?;
        let origin_label = discovery_origin_label(domain, &sources);
        Self::from_sources(&sources, origin_label)
    }

    fn from_sources(
        sources: &[CatalogSourceCandidate],
        origin_label: String,
    ) -> Result<Self, String> {
        if sources.is_empty() {
            return Err("No catalog sources were provided".to_string());
        }
        let mut entries: HashMap<String, GenomeCatalogEntry> = HashMap::new();
        let mut source_files: HashMap<String, PathBuf> = HashMap::new();
        let mut base_dir: Option<PathBuf> = None;
        for source in sources {
            if base_dir.is_none() {
                base_dir = Some(Self::catalog_source_base_dir(&source.path));
            }
            Self::merge_catalog_source(
                &source.path,
                &source.path.display().to_string(),
                &mut entries,
                &mut source_files,
            )?;
        }
        validate_catalog_entries(&origin_label, &entries)?;
        let catalog_path = if sources.len() == 1 {
            let source_path = &sources[0].path;
            if fs::metadata(source_path)
                .map(|metadata| metadata.is_file())
                .unwrap_or(false)
            {
                Some(source_path.clone())
            } else {
                None
            }
        } else {
            None
        };
        let helper_semantics_vocabulary =
            if entries.values().any(Self::entry_has_helper_interpretation) {
                HelperConstructVocabularyIndex::from_default_discovery()?
            } else {
                HelperConstructVocabularyIndex::default()
            };
        Ok(Self {
            entries,
            catalog_base_dir: base_dir.unwrap_or_else(|| PathBuf::from(".")),
            catalog_path,
            catalog_origin_label: origin_label,
            helper_semantics_vocabulary,
        })
    }

    fn catalog_source_base_dir(path: &Path) -> PathBuf {
        if fs::metadata(path)
            .map(|metadata| metadata.is_dir())
            .unwrap_or(false)
        {
            path.to_path_buf()
        } else {
            path.parent()
                .map(Path::to_path_buf)
                .unwrap_or_else(|| PathBuf::from("."))
        }
    }

    fn merge_catalog_source(
        path: &Path,
        display_path: &str,
        entries: &mut HashMap<String, GenomeCatalogEntry>,
        source_files: &mut HashMap<String, PathBuf>,
    ) -> Result<(), String> {
        let catalog_path = PathBuf::from(path);
        let metadata = fs::metadata(&catalog_path)
            .map_err(|e| format!("Could not read genome catalog '{display_path}': {e}"))?;
        if metadata.is_dir() {
            return Self::merge_json_directory(&catalog_path, display_path, entries, source_files);
        }
        Self::merge_single_json_file(&catalog_path, display_path, entries, source_files)
    }

    fn merge_single_json_file(
        path: &Path,
        display_path: &str,
        entries: &mut HashMap<String, GenomeCatalogEntry>,
        source_files: &mut HashMap<String, PathBuf>,
    ) -> Result<(), String> {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("Could not read genome catalog '{display_path}': {e}"))?;
        let mut parsed: HashMap<String, GenomeCatalogEntry> = serde_json::from_str(&text)
            .map_err(|e| format!("Could not parse genome catalog '{display_path}': {e}"))?;
        let base = path
            .parent()
            .map(Path::to_path_buf)
            .unwrap_or_else(|| PathBuf::from("."));
        let mut keys: Vec<String> = parsed.keys().cloned().collect();
        keys.sort_unstable();
        for key in keys {
            let mut entry = parsed.remove(&key).ok_or_else(|| {
                format!(
                    "Catalog entry '{}' disappeared while loading '{}'",
                    key, display_path
                )
            })?;
            if let Some(previous) = source_files.get(&key) {
                return Err(format!(
                    "Duplicate genome/helper entry '{}' found in '{}' and '{}'",
                    key,
                    previous.display(),
                    path.display()
                ));
            }
            entry.source_base_dir = Some(base.clone());
            source_files.insert(key.clone(), path.to_path_buf());
            entries.insert(key, entry);
        }
        Ok(())
    }

    fn merge_json_directory(
        path: &Path,
        display_path: &str,
        entries: &mut HashMap<String, GenomeCatalogEntry>,
        source_files: &mut HashMap<String, PathBuf>,
    ) -> Result<(), String> {
        let read_dir = fs::read_dir(path).map_err(|e| {
            format!("Could not read genome catalog directory '{display_path}': {e}")
        })?;
        let mut json_files: Vec<PathBuf> = vec![];
        for row in read_dir {
            let row = row.map_err(|e| {
                format!("Could not iterate genome catalog directory '{display_path}': {e}")
            })?;
            let file_type = row.file_type().map_err(|e| {
                format!(
                    "Could not inspect genome catalog directory entry '{}' in '{}': {e}",
                    row.path().display(),
                    display_path
                )
            })?;
            if !file_type.is_file() {
                continue;
            }
            let file_path = row.path();
            if file_path
                .extension()
                .and_then(|value| value.to_str())
                .map(|value| value.eq_ignore_ascii_case("json"))
                .unwrap_or(false)
            {
                json_files.push(file_path);
            }
        }
        json_files.sort();
        if json_files.is_empty() {
            return Err(format!(
                "Genome catalog directory '{}' does not contain any .json files",
                display_path
            ));
        }

        for file_path in &json_files {
            let file_label = file_path.display().to_string();
            let text = fs::read_to_string(file_path)
                .map_err(|e| format!("Could not read genome catalog '{}': {e}", file_label))?;
            let mut parsed: HashMap<String, GenomeCatalogEntry> = serde_json::from_str(&text)
                .map_err(|e| format!("Could not parse genome catalog '{}': {e}", file_label))?;
            let base = file_path
                .parent()
                .map(Path::to_path_buf)
                .unwrap_or_else(|| path.to_path_buf());
            let mut keys: Vec<String> = parsed.keys().cloned().collect();
            keys.sort_unstable();
            for key in keys {
                let mut entry = parsed.remove(&key).ok_or_else(|| {
                    format!(
                        "Catalog entry '{}' disappeared while loading '{}'",
                        key, file_label
                    )
                })?;
                if let Some(previous) = source_files.get(&key) {
                    return Err(format!(
                        "Duplicate genome/helper entry '{}' found in '{}' and '{}'",
                        key,
                        previous.display(),
                        file_path.display()
                    ));
                }
                entry.source_base_dir = Some(base.clone());
                source_files.insert(key.clone(), file_path.clone());
                entries.insert(key, entry);
            }
        }
        Ok(())
    }

    /// List catalog genome ids in deterministic sorted order.
    pub fn list_genomes(&self) -> Vec<String> {
        self.list_genomes_filtered(None)
    }

    /// List catalog ids in deterministic sorted order with optional metadata search.
    pub fn list_genomes_filtered(&self, filter: Option<&str>) -> Vec<String> {
        let mut names: Vec<String> = self
            .list_entries(filter)
            .into_iter()
            .map(|entry| entry.genome_id)
            .collect();
        names.sort_unstable();
        names
    }

    /// List catalog entries with optional metadata search across ids, aliases,
    /// tags, summaries, procurement fields, and helper-construct semantics.
    pub fn list_entries(&self, filter: Option<&str>) -> Vec<GenomeCatalogListEntry> {
        let mut rows: Vec<GenomeCatalogListEntry> = vec![];
        for genome_id in self.list_genomes_unfiltered() {
            let Some(entry) = self.entries.get(&genome_id) else {
                continue;
            };
            if !self.entry_matches_filter(&genome_id, entry, filter) {
                continue;
            }
            let interpretation = self
                .helper_construct_interpretation(&genome_id)
                .unwrap_or(None);
            rows.push(GenomeCatalogListEntry {
                genome_id,
                description: entry.description.clone(),
                summary: entry.summary.clone(),
                aliases: self.entry_aliases(entry),
                tags: entry.tags.clone(),
                search_terms: entry.search_terms.clone(),
                species: entry.species.clone(),
                helper_kind: entry.helper_kind.clone(),
                host_system: entry.host_system.clone(),
                sequence_availability: entry.sequence_availability.clone(),
                redistribution_status: entry.redistribution_status.clone(),
                biological_safety_note: entry.biological_safety_note.clone(),
                usable_as_empty_backbone: entry.usable_as_empty_backbone,
                metadata_only_candidate: is_metadata_only_catalog_entry(entry),
                procurement: entry.procurement.clone(),
                sequence_expectation: entry.sequence_expectation.clone(),
                semantics: entry.semantics.clone(),
                interpretation,
            });
        }
        rows
    }

    /// Return deterministic catalog-health issues for helper/vector records.
    ///
    /// This doctor intentionally checks only structured fields. It does not
    /// inspect free-text descriptions for implied biology or commercial status.
    pub fn doctor_helper_vector_catalog(
        &self,
        catalog_path: impl Into<String>,
    ) -> HelperVectorCatalogDoctorReport {
        let mut issues = vec![];
        for genome_id in self.list_genomes_unfiltered() {
            let Some(entry) = self.entries.get(&genome_id) else {
                continue;
            };
            Self::push_helper_vector_catalog_issues(&genome_id, entry, &mut issues);
        }
        HelperVectorCatalogDoctorReport {
            schema: "gentle.helper_vector_catalog_doctor.v1".to_string(),
            catalog_path: catalog_path.into(),
            issue_count: issues.len(),
            issues,
        }
    }

    /// Return compact helper/vector cards as a pure structured-field projection.
    pub fn helper_vector_cards(
        &self,
        catalog_path: impl Into<String>,
        filter: Option<&str>,
    ) -> HelperVectorCardReport {
        let filter_text = filter
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(str::to_string);
        let cards = self
            .list_entries(filter_text.as_deref())
            .into_iter()
            .map(Self::helper_vector_card_from_list_entry)
            .collect::<Vec<_>>();
        HelperVectorCardReport {
            schema: "gentle.helper_vector_card.v1".to_string(),
            catalog_path: catalog_path.into(),
            filter: filter_text,
            card_count: cards.len(),
            cards,
        }
    }

    fn helper_vector_card_from_list_entry(entry: GenomeCatalogListEntry) -> HelperVectorCard {
        let (affordances, constraints, components, relationships) =
            if let Some(semantics) = entry.semantics.as_ref() {
                (
                    semantics.affordances.clone(),
                    semantics.constraints.clone(),
                    semantics.components.clone(),
                    semantics.relationships.clone(),
                )
            } else {
                (vec![], vec![], vec![], vec![])
            };
        HelperVectorCard {
            helper_id: entry.genome_id,
            description: entry.description,
            summary: entry.summary,
            aliases: entry.aliases,
            tags: entry.tags,
            helper_kind: entry.helper_kind,
            host_system: entry.host_system,
            sequence_availability: entry.sequence_availability,
            redistribution_status: entry.redistribution_status,
            biological_safety_note: entry.biological_safety_note,
            usable_as_empty_backbone: entry.usable_as_empty_backbone,
            metadata_only_candidate: entry.metadata_only_candidate,
            procurement: entry.procurement,
            sequence_expectation: entry.sequence_expectation,
            affordances,
            constraints,
            components,
            relationships,
        }
    }

    fn push_helper_vector_catalog_issues(
        genome_id: &str,
        entry: &GenomeCatalogEntry,
        issues: &mut Vec<HelperVectorCatalogDoctorIssue>,
    ) {
        if Self::helper_vector_doctor_should_skip_host_reference(genome_id, entry) {
            return;
        }
        if !has_non_empty(&entry.helper_kind) {
            Self::push_helper_vector_catalog_issue(
                issues,
                genome_id,
                "missing-helper-kind",
                "warning",
                "helper/vector entries should declare helper_kind for deterministic grouping",
                Some("helper_kind"),
            );
        }
        if !has_non_empty(&entry.host_system) {
            Self::push_helper_vector_catalog_issue(
                issues,
                genome_id,
                "missing-host-system",
                "warning",
                "helper/vector entries should declare host_system for planning and GUI filtering",
                Some("host_system"),
            );
        }
        if !has_non_empty(&entry.sequence_availability) {
            Self::push_helper_vector_catalog_issue(
                issues,
                genome_id,
                "missing-sequence-availability",
                "warning",
                "helper/vector entries should state whether sequence data is bundled, public, local, commercial, or pending review",
                Some("sequence_availability"),
            );
        }
        if !has_non_empty(&entry.redistribution_status) {
            Self::push_helper_vector_catalog_issue(
                issues,
                genome_id,
                "missing-redistribution-status",
                "warning",
                "helper/vector entries should state whether redistribution is clear, restricted, or pending review",
                Some("redistribution_status"),
            );
        }
        if !has_non_empty(&entry.biological_safety_note) {
            Self::push_helper_vector_catalog_issue(
                issues,
                genome_id,
                "missing-biological-safety-note",
                "warning",
                "helper/vector entries should carry a brief biological-safety note or local-review reminder",
                Some("biological_safety_note"),
            );
        }
        if entry.usable_as_empty_backbone.is_none() {
            Self::push_helper_vector_catalog_issue(
                issues,
                genome_id,
                "missing-empty-backbone-flag",
                "warning",
                "helper/vector entries should explicitly state whether they are usable as empty backbones",
                Some("usable_as_empty_backbone"),
            );
        }
        let helper_kind = entry
            .helper_kind
            .as_deref()
            .map(HelperConstructInterpretation::normalize_semantic_token)
            .unwrap_or_default();
        if helper_kind == "helper_phage" && entry.usable_as_empty_backbone == Some(true) {
            Self::push_helper_vector_catalog_issue(
                issues,
                genome_id,
                "helper-phage-marked-empty-backbone",
                "error",
                "helper phage records should not be marked usable as empty plasmid backbones",
                Some("usable_as_empty_backbone"),
            );
        }
        let component_count = entry
            .semantics
            .as_ref()
            .map(|semantics| semantics.components.len())
            .unwrap_or(0);
        if helper_kind.contains("vector") && component_count == 0 {
            Self::push_helper_vector_catalog_issue(
                issues,
                genome_id,
                "missing-structured-components",
                "warning",
                "vector records should describe markers, origins, promoters, or cloning/display context as structured semantics components",
                Some("semantics.components"),
            );
        }
    }

    fn helper_vector_doctor_should_skip_host_reference(
        genome_id: &str,
        entry: &GenomeCatalogEntry,
    ) -> bool {
        genome_id.starts_with("Host ")
            || entry
                .helper_kind
                .as_deref()
                .map(HelperConstructInterpretation::normalize_semantic_token)
                .as_deref()
                == Some("host_reference")
    }

    fn push_helper_vector_catalog_issue(
        issues: &mut Vec<HelperVectorCatalogDoctorIssue>,
        genome_id: &str,
        code: &str,
        severity: &str,
        message: &str,
        field: Option<&str>,
    ) {
        issues.push(HelperVectorCatalogDoctorIssue {
            helper_id: genome_id.to_string(),
            code: code.to_string(),
            severity: severity.to_string(),
            message: message.to_string(),
            field: field.map(str::to_string),
        });
    }

    /// Return the normalized helper-construct interpretation for one catalog
    /// entry when helper semantics are available.
    pub fn helper_construct_interpretation(
        &self,
        genome_id: &str,
    ) -> Result<Option<HelperConstructInterpretation>, String> {
        let entry = self.entry(genome_id)?;
        Ok(Self::interpret_helper_construct_entry(
            genome_id,
            entry,
            &self.entry_aliases(entry),
            &self.helper_semantics_vocabulary,
        ))
    }

    /// Return the exact sequence expectation for one helper/vector catalog id.
    pub fn helper_vector_sequence_expectation(
        &self,
        helper_id: &str,
    ) -> Result<Option<HelperVectorSequenceExpectation>, String> {
        Ok(self.entry(helper_id)?.sequence_expectation.clone())
    }

    /// Resolve an exact helper/vector expectation by accession. A caller may
    /// omit the version, but validation still uses the catalog's versioned id.
    pub fn helper_vector_sequence_expectation_for_accession(
        &self,
        accession: &str,
    ) -> Option<(String, HelperVectorSequenceExpectation)> {
        let requested = accession.trim().to_ascii_uppercase();
        let requested_base = requested.split('.').next().unwrap_or(requested.as_str());
        self.list_genomes_unfiltered()
            .into_iter()
            .find_map(|helper_id| {
                let expectation = self
                    .entries
                    .get(&helper_id)?
                    .sequence_expectation
                    .as_ref()?;
                let expected = expectation.accession_version.trim().to_ascii_uppercase();
                let expected_base = expected.split('.').next().unwrap_or(expected.as_str());
                (requested == expected || requested_base == expected_base)
                    .then(|| (helper_id, expectation.clone()))
            })
    }

    fn list_genomes_unfiltered(&self) -> Vec<String> {
        let mut names: Vec<String> = self.entries.keys().cloned().collect();
        names.sort_unstable();
        names
    }

    /// Path to the backing JSON catalog file, when this catalog was loaded
    /// from one.
    pub fn catalog_path(&self) -> Option<&Path> {
        self.catalog_path.as_deref()
    }

    /// Human-facing origin label for this catalog source.
    pub fn catalog_origin_label(&self) -> &str {
        &self.catalog_origin_label
    }

    /// Return whether the backing catalog file appears writable in place.
    pub fn catalog_file_is_writable(&self) -> bool {
        self.catalog_path()
            .map(catalog_path_is_writable)
            .unwrap_or(false)
    }

    /// Return whether any entry can participate in the Ensembl refresh flow.
    pub fn has_ensembl_updatable_entries(&self) -> bool {
        self.entries
            .values()
            .any(|entry| ensembl_template_metadata(entry).is_some())
    }

    fn entry_matches_filter(
        &self,
        genome_id: &str,
        entry: &GenomeCatalogEntry,
        filter: Option<&str>,
    ) -> bool {
        let Some(filter) = filter.map(str::trim).filter(|value| !value.is_empty()) else {
            return true;
        };
        let needle = Self::normalize_genome_lookup_token(filter);
        if needle.is_empty() {
            return true;
        }
        self.entry_search_terms(genome_id, entry)
            .into_iter()
            .map(|value| Self::normalize_genome_lookup_token(&value))
            .any(|value| value.contains(&needle))
    }

    fn entry_aliases(&self, entry: &GenomeCatalogEntry) -> Vec<String> {
        let mut aliases = entry.aliases.clone();
        for value in [
            entry.ncbi_assembly_name.as_ref(),
            entry.ncbi_assembly_accession.as_ref(),
            entry.genbank_accession.as_ref(),
        ]
        .into_iter()
        .flatten()
        {
            aliases.push(value.clone());
        }
        aliases.sort_unstable();
        aliases.dedup();
        aliases
    }

    fn interpret_helper_construct_entry(
        genome_id: &str,
        entry: &GenomeCatalogEntry,
        aliases: &[String],
        vocabulary: &HelperConstructVocabularyIndex,
    ) -> Option<HelperConstructInterpretation> {
        if !Self::entry_has_helper_interpretation(entry) {
            return None;
        }

        let helper_kinds = entry
            .helper_kind
            .as_ref()
            .map(|value| vec![value.clone()])
            .unwrap_or_default();
        let host_systems = entry
            .host_system
            .as_ref()
            .map(|value| vec![value.clone()])
            .unwrap_or_default();
        let constraints = entry
            .semantics
            .as_ref()
            .map(|semantics| Self::dedup_sorted_strings(semantics.constraints.clone()))
            .unwrap_or_default();
        let procurement_channels = Self::helper_construct_procurement_channels(entry);
        let components = entry
            .semantics
            .as_ref()
            .map(|semantics| {
                let mut components: Vec<HelperConstructInterpretationComponent> = semantics
                    .components
                    .iter()
                    .map(Self::normalize_interpretation_component)
                    .collect();
                components.sort_by(|left, right| {
                    (
                        left.kind.as_str(),
                        left.label.as_deref().unwrap_or(""),
                        left.id.as_str(),
                    )
                        .cmp(&(
                            right.kind.as_str(),
                            right.label.as_deref().unwrap_or(""),
                            right.id.as_str(),
                        ))
                });
                components
            })
            .unwrap_or_default();
        let relationships = entry
            .semantics
            .as_ref()
            .map(|semantics| {
                let mut relationships = semantics.relationships.clone();
                relationships.sort_by(|left, right| {
                    (
                        left.predicate.as_str(),
                        left.subject.as_str(),
                        left.object.as_str(),
                        left.note.as_deref().unwrap_or(""),
                    )
                        .cmp(&(
                            right.predicate.as_str(),
                            right.subject.as_str(),
                            right.object.as_str(),
                            right.note.as_deref().unwrap_or(""),
                        ))
                });
                relationships.dedup();
                relationships
            })
            .unwrap_or_default();

        let mut interpretation = HelperConstructInterpretation {
            helper_id: genome_id.to_string(),
            description: entry.description.clone(),
            summary: entry.summary.clone(),
            aliases: aliases.to_vec(),
            helper_kinds,
            host_systems,
            offered_functions: Self::derive_helper_construct_offered_functions(entry),
            constraints,
            procurement_channels,
            local_variant_unpublished: entry.local_variant_unpublished.unwrap_or(false),
            normalized_terms: vec![],
            routine_hints: vec![],
            components,
            relationships,
        };
        interpretation.normalized_terms =
            interpretation.derive_normalized_terms_with_vocabulary(Some(vocabulary));
        interpretation.routine_hints =
            interpretation.derive_routine_hints_with_vocabulary(Some(vocabulary));
        Some(interpretation)
    }

    fn entry_has_helper_interpretation(entry: &GenomeCatalogEntry) -> bool {
        entry.helper_kind.is_some()
            || entry.host_system.is_some()
            || entry.procurement.is_some()
            || entry.sequence_expectation.is_some()
            || entry.semantics.is_some()
            || entry.local_variant_unpublished.unwrap_or(false)
    }

    fn normalize_interpretation_component(
        component: &HelperConstructComponent,
    ) -> HelperConstructInterpretationComponent {
        HelperConstructInterpretationComponent {
            id: component.id.clone(),
            kind: component.kind.clone(),
            label: component.label.clone(),
            description: component.description.clone(),
            tags: Self::dedup_sorted_strings(component.tags.clone()),
            attributes: component
                .attributes
                .iter()
                .map(|(key, value)| (key.clone(), value.clone()))
                .collect(),
        }
    }

    fn helper_construct_procurement_channels(entry: &GenomeCatalogEntry) -> Vec<String> {
        let mut channels = BTreeSet::new();
        if entry.local_variant_unpublished.unwrap_or(false) {
            channels.insert("lab_local_unpublished".to_string());
        }
        if let Some(procurement) = entry.procurement.as_ref() {
            if procurement.vendor_name.is_some() {
                channels.insert("vendor_named".to_string());
            }
            if procurement.vendor_name.is_some() && procurement.catalog_number.is_some() {
                channels.insert("vendor_catalog".to_string());
            }
            if procurement.order_url.is_some() {
                channels.insert("order_url_available".to_string());
            }
            if procurement.reference_url.is_some() {
                channels.insert("reference_url_available".to_string());
            }
        }
        channels.into_iter().collect()
    }

    fn helper_component_kind_default_function(kind: &str) -> Option<&'static str> {
        match kind.trim().to_ascii_lowercase().as_str() {
            "fusion_tag" => Some("fusion_tagging"),
            "protease_site" => Some("protease_cleavage"),
            "cloning_site" => Some("insert_cloning"),
            "selectable_marker" => Some("selection"),
            "screening_marker" => Some("screening"),
            "reporter" => Some("reporting"),
            "origin" => Some("replication"),
            "promoter" => Some("expression_control"),
            "terminator" => Some("transcription_termination"),
            _ => None,
        }
    }

    fn relationship_default_function(predicate: &str) -> Option<&'static str> {
        match predicate.trim().to_ascii_lowercase().as_str() {
            "in_frame_with" => Some("in_frame_fusion_design"),
            "cleaved_by" => Some("protease_cleavage"),
            _ => None,
        }
    }

    fn derive_helper_construct_offered_functions(entry: &GenomeCatalogEntry) -> Vec<String> {
        let mut functions = BTreeSet::new();
        if let Some(semantics) = entry.semantics.as_ref() {
            for affordance in &semantics.affordances {
                let trimmed = affordance.trim();
                if !trimmed.is_empty() {
                    functions.insert(trimmed.to_string());
                }
            }
            for component in &semantics.components {
                if let Some(function) =
                    Self::helper_component_kind_default_function(component.kind.as_str())
                {
                    functions.insert(function.to_string());
                }
            }
            for relationship in &semantics.relationships {
                if let Some(function) =
                    Self::relationship_default_function(relationship.predicate.as_str())
                {
                    functions.insert(function.to_string());
                }
            }
        }
        functions.into_iter().collect()
    }

    fn dedup_sorted_strings(values: Vec<String>) -> Vec<String> {
        let mut seen = BTreeSet::new();
        for value in values {
            let trimmed = value.trim();
            if !trimmed.is_empty() {
                seen.insert(trimmed.to_string());
            }
        }
        seen.into_iter().collect()
    }

    fn entry_search_terms(&self, genome_id: &str, entry: &GenomeCatalogEntry) -> Vec<String> {
        let mut values: Vec<String> = vec![genome_id.to_string()];
        if let Some(description) = entry.description.as_ref() {
            values.push(description.clone());
        }
        if let Some(summary) = entry.summary.as_ref() {
            values.push(summary.clone());
        }
        values.extend(self.entry_aliases(entry));
        values.extend(entry.tags.clone());
        values.extend(entry.search_terms.clone());
        if let Some(species) = entry.species.as_ref() {
            values.push(species.clone());
        }
        if let Some(helper_kind) = entry.helper_kind.as_ref() {
            values.push(helper_kind.clone());
        }
        if let Some(host_system) = entry.host_system.as_ref() {
            values.push(host_system.clone());
        }
        if let Some(sequence_availability) = entry.sequence_availability.as_ref() {
            values.push(sequence_availability.clone());
        }
        if let Some(redistribution_status) = entry.redistribution_status.as_ref() {
            values.push(redistribution_status.clone());
        }
        if let Some(biological_safety_note) = entry.biological_safety_note.as_ref() {
            values.push(biological_safety_note.clone());
        }
        if let Some(usable_as_empty_backbone) = entry.usable_as_empty_backbone {
            values.push(format!(
                "usable_as_empty_backbone={}",
                usable_as_empty_backbone
            ));
        }
        if let Some(procurement) = entry.procurement.as_ref() {
            for value in [
                procurement.vendor_name.as_ref(),
                procurement.catalog_number.as_ref(),
                procurement.order_url.as_ref(),
                procurement.reference_url.as_ref(),
                procurement.notes.as_ref(),
            ]
            .into_iter()
            .flatten()
            {
                values.push(value.clone());
            }
        }
        if let Some(expectation) = entry.sequence_expectation.as_ref() {
            values.extend([
                expectation.schema.clone(),
                expectation.provider.clone(),
                expectation.product_name.clone(),
                expectation.catalog_number.clone(),
                expectation.accession_version.clone(),
                expectation.expected_topology.clone(),
            ]);
        }
        if let Some(semantics) = entry.semantics.as_ref() {
            if let Some(schema) = semantics.schema.as_ref() {
                values.push(schema.clone());
            }
            values.extend(semantics.affordances.clone());
            values.extend(semantics.constraints.clone());
            for component in &semantics.components {
                values.push(component.id.clone());
                values.push(component.kind.clone());
                if let Some(label) = component.label.as_ref() {
                    values.push(label.clone());
                }
                if let Some(description) = component.description.as_ref() {
                    values.push(description.clone());
                }
                values.extend(component.tags.clone());
                values.extend(component.attributes.values().cloned());
            }
            for relationship in &semantics.relationships {
                values.push(relationship.subject.clone());
                values.push(relationship.predicate.clone());
                values.push(relationship.object.clone());
                if let Some(note) = relationship.note.as_ref() {
                    values.push(note.clone());
                }
            }
        }
        values
    }

    /// Remove one prepared install directory from the resolved cache root.
    ///
    /// This mutates only on-disk prepared artifacts; it does not edit the
    /// genome catalog entry itself.
    pub fn remove_prepared_genome_install(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<PreparedGenomeRemovalReport, String> {
        let entry = self.entry(genome_id)?;
        let install_dir = self.install_dir(genome_id, entry, cache_dir_override);
        let removed = if install_dir.exists() {
            fs::remove_dir_all(&install_dir).map_err(|e| {
                format!(
                    "Could not remove prepared genome install '{}' for '{}': {e}",
                    install_dir.display(),
                    genome_id
                )
            })?;
            true
        } else {
            false
        };
        let cache_dir = self
            .cache_dir_path_for_entry(entry, cache_dir_override)
            .to_string_lossy()
            .to_string();
        Ok(PreparedGenomeRemovalReport {
            genome_id: genome_id.to_string(),
            cache_dir,
            install_dir: canonical_or_display(&install_dir),
            removed,
        })
    }

    /// Preview possible Ensembl-catalog refreshes without writing anything.
    pub fn preview_ensembl_catalog_updates(&self) -> Result<EnsemblCatalogUpdatePreview, String> {
        self.preview_ensembl_catalog_updates_with_fetcher(&fetch_http_text_with_retry)
    }

    /// Apply Ensembl catalog refreshes and write an updated JSON catalog.
    ///
    /// When `output_catalog_path` is `None`, the original backing file is
    /// updated in place.
    pub fn apply_ensembl_catalog_updates(
        &self,
        output_catalog_path: Option<&str>,
    ) -> Result<EnsemblCatalogUpdateReport, String> {
        self.apply_ensembl_catalog_updates_with_fetcher(
            output_catalog_path,
            &fetch_http_text_with_retry,
        )
    }

    /// Discover species that Ensembl currently appears to expose with both
    /// sequence and annotation listings.
    pub fn discover_ensembl_installable_genomes(
        collection_filter: Option<&str>,
        filter: Option<&str>,
    ) -> Result<EnsemblInstallableGenomeCatalog, String> {
        discover_ensembl_installable_genomes_with_fetcher(
            collection_filter,
            filter,
            &fetch_http_text_with_retry,
        )
    }

    /// Preview how one Ensembl species directory would be promoted into this
    /// catalog for a quick install.
    pub fn preview_ensembl_quick_install(
        &self,
        collection: &str,
        species_dir: &str,
        output_catalog_path: Option<&str>,
        genome_id: Option<&str>,
    ) -> Result<EnsemblQuickInstallPreview, String> {
        self.preview_ensembl_quick_install_for_domain(
            false,
            collection,
            species_dir,
            output_catalog_path,
            genome_id,
        )
    }

    pub(crate) fn preview_ensembl_quick_install_for_domain(
        &self,
        helper_mode: bool,
        collection: &str,
        species_dir: &str,
        output_catalog_path: Option<&str>,
        genome_id: Option<&str>,
    ) -> Result<EnsemblQuickInstallPreview, String> {
        self.preview_ensembl_quick_install_with_fetcher(
            helper_mode,
            collection,
            species_dir,
            output_catalog_path,
            genome_id,
            &fetch_http_text_with_retry,
        )
    }

    /// Materialize one Ensembl-discovered candidate into a catalog entry.
    pub fn apply_ensembl_quick_install(
        &self,
        collection: &str,
        species_dir: &str,
        output_catalog_path: Option<&str>,
        genome_id: Option<&str>,
    ) -> Result<EnsemblQuickInstallCatalogWriteReport, String> {
        self.apply_ensembl_quick_install_for_domain(
            false,
            collection,
            species_dir,
            output_catalog_path,
            genome_id,
        )
    }

    pub(crate) fn apply_ensembl_quick_install_for_domain(
        &self,
        helper_mode: bool,
        collection: &str,
        species_dir: &str,
        output_catalog_path: Option<&str>,
        genome_id: Option<&str>,
    ) -> Result<EnsemblQuickInstallCatalogWriteReport, String> {
        self.apply_ensembl_quick_install_with_fetcher(
            helper_mode,
            collection,
            species_dir,
            output_catalog_path,
            genome_id,
            &fetch_http_text_with_retry,
        )
    }

    /// Write and then prepare one Ensembl-discovered candidate.
    pub fn quick_install_ensembl_genome_once_with_progress(
        &self,
        collection: &str,
        species_dir: &str,
        output_catalog_path: Option<&str>,
        genome_id: Option<&str>,
        cache_dir: Option<&str>,
        on_progress: &mut dyn FnMut(PrepareGenomeProgress) -> bool,
    ) -> Result<EnsemblQuickInstallReport, String> {
        self.quick_install_ensembl_genome_once_with_progress_for_domain(
            false,
            collection,
            species_dir,
            output_catalog_path,
            genome_id,
            cache_dir,
            on_progress,
        )
    }

    pub(crate) fn quick_install_ensembl_genome_once_with_progress_for_domain(
        &self,
        helper_mode: bool,
        collection: &str,
        species_dir: &str,
        output_catalog_path: Option<&str>,
        genome_id: Option<&str>,
        cache_dir: Option<&str>,
        on_progress: &mut dyn FnMut(PrepareGenomeProgress) -> bool,
    ) -> Result<EnsemblQuickInstallReport, String> {
        self.quick_install_ensembl_genome_once_with_progress_and_fetcher(
            helper_mode,
            collection,
            species_dir,
            output_catalog_path,
            genome_id,
            cache_dir,
            on_progress,
            &fetch_http_text_with_retry,
        )
    }

    fn preview_ensembl_quick_install_with_fetcher(
        &self,
        helper_mode: bool,
        collection: &str,
        species_dir: &str,
        output_catalog_path: Option<&str>,
        genome_id: Option<&str>,
        fetch_text: &dyn Fn(&str) -> Result<String, String>,
    ) -> Result<EnsemblQuickInstallPreview, String> {
        let domain = CatalogDomain::from_helper_mode(helper_mode);
        let resolved = resolve_current_ensembl_candidate(collection, species_dir, fetch_text)?;
        let requested_genome_id = genome_id.map(str::trim).filter(|value| !value.is_empty());
        let genome_id = requested_genome_id
            .map(|value| value.to_string())
            .unwrap_or_else(|| {
                default_ensembl_quick_install_genome_id(
                    &resolved.display_name,
                    &resolved.template.file_stem,
                    resolved.template.release,
                    &resolved.template.collection,
                )
            });
        let write_mode = resolve_ensembl_quick_install_write_mode(
            self,
            output_catalog_path,
            &genome_id,
            domain,
        )?;
        let output_path = resolve_ensembl_quick_install_output_path(
            self,
            output_catalog_path,
            &resolved.template,
            domain,
        )?;
        validate_ensembl_quick_install_target(
            self,
            &output_path,
            write_mode,
            &genome_id,
            &resolved.template,
        )?;
        let catalog_entry_action = if write_mode == EnsemblQuickInstallWriteMode::FullCatalog {
            match self.entries.get(&genome_id) {
                Some(_) => "refresh_existing_entry",
                None => "add_new_entry",
            }
        } else {
            match load_catalog_entries_from_optional_file(&output_path)?.contains_key(&genome_id) {
                true => "refresh_overlay_entry",
                false => "add_overlay_entry",
            }
        };
        let mut warnings = vec![];
        if write_mode == EnsemblQuickInstallWriteMode::OverlayEntry {
            warnings.push(
                "Current catalog source is discovery/overlay-based, so the quick install will write only the new Ensembl entry into an overlay catalog fragment.".to_string(),
            );
        }
        Ok(EnsemblQuickInstallPreview {
            collection: resolved.template.collection.clone(),
            species_dir: resolved.template.species_dir.clone(),
            display_name: resolved.display_name,
            file_stem: resolved.template.file_stem.clone(),
            release: resolved.template.release,
            genome_id,
            catalog_origin_label: self.catalog_origin_label().to_string(),
            output_catalog_path: output_path.display().to_string(),
            catalog_write_mode: write_mode.label().to_string(),
            catalog_entry_action: catalog_entry_action.to_string(),
            sequence_remote: resolved.sequence_remote,
            annotations_remote: resolved.annotations_remote,
            warnings,
        })
    }

    fn apply_ensembl_quick_install_with_fetcher(
        &self,
        helper_mode: bool,
        collection: &str,
        species_dir: &str,
        output_catalog_path: Option<&str>,
        genome_id: Option<&str>,
        fetch_text: &dyn Fn(&str) -> Result<String, String>,
    ) -> Result<EnsemblQuickInstallCatalogWriteReport, String> {
        let preview = self.preview_ensembl_quick_install_with_fetcher(
            helper_mode,
            collection,
            species_dir,
            output_catalog_path,
            genome_id,
            fetch_text,
        )?;
        let entry = build_ensembl_quick_install_catalog_entry(
            &preview,
            CatalogDomain::from_helper_mode(helper_mode),
        );
        let output_path = PathBuf::from(&preview.output_catalog_path);
        match preview.catalog_write_mode.as_str() {
            "full_catalog" => {
                let mut next_entries = self.entries.clone();
                next_entries.insert(preview.genome_id.clone(), entry);
                let in_place = self
                    .catalog_path()
                    .map(|path| path == output_path.as_path())
                    .unwrap_or(false);
                write_catalog_entries_to_path(
                    &output_path,
                    &next_entries,
                    in_place,
                    self.catalog_path(),
                )?;
            }
            "overlay_entry" => {
                let mut next_entries = load_catalog_entries_from_optional_file(&output_path)?;
                next_entries.insert(preview.genome_id.clone(), entry);
                write_catalog_entries_to_path(&output_path, &next_entries, false, None)?;
            }
            other => {
                return Err(format!(
                    "Unsupported Ensembl quick-install write mode '{}'",
                    other
                ));
            }
        }
        Ok(EnsemblQuickInstallCatalogWriteReport {
            preview,
            wrote_catalog: true,
        })
    }

    fn quick_install_ensembl_genome_once_with_progress_and_fetcher(
        &self,
        helper_mode: bool,
        collection: &str,
        species_dir: &str,
        output_catalog_path: Option<&str>,
        genome_id: Option<&str>,
        cache_dir: Option<&str>,
        on_progress: &mut dyn FnMut(PrepareGenomeProgress) -> bool,
        fetch_text: &dyn Fn(&str) -> Result<String, String>,
    ) -> Result<EnsemblQuickInstallReport, String> {
        let write_report = self.apply_ensembl_quick_install_with_fetcher(
            helper_mode,
            collection,
            species_dir,
            output_catalog_path,
            genome_id,
            fetch_text,
        )?;
        let catalog = GenomeCatalog::from_json_file(&write_report.preview.output_catalog_path)?;
        let prepare_report = catalog.prepare_genome_once_with_progress(
            &write_report.preview.genome_id,
            cache_dir,
            on_progress,
        )?;
        Ok(EnsemblQuickInstallReport {
            preview: write_report.preview,
            wrote_catalog: write_report.wrote_catalog,
            prepare_report,
        })
    }

    /// Remove one genome entry from the backing JSON catalog.
    pub fn remove_catalog_entry(
        &self,
        genome_id: &str,
        output_catalog_path: Option<&str>,
    ) -> Result<GenomeCatalogEntryRemovalReport, String> {
        let source_path = self.catalog_path().ok_or_else(|| {
            "This genome catalog is not backed by a writable JSON file path".to_string()
        })?;
        let output_path = resolve_catalog_output_path(source_path, output_catalog_path)?;
        let mut next_entries = self.entries.clone();
        if next_entries.remove(genome_id).is_none() {
            return Err(format!(
                "Genome catalog entry '{}' was not found in '{}'",
                genome_id,
                source_path.display()
            ));
        }
        write_catalog_entries_to_path(
            &output_path,
            &next_entries,
            output_catalog_path.is_none(),
            Some(source_path),
        )?;
        Ok(GenomeCatalogEntryRemovalReport {
            genome_id: genome_id.to_string(),
            catalog_path: source_path.display().to_string(),
            output_catalog_path: output_path.display().to_string(),
            removed: true,
        })
    }

    fn preview_ensembl_catalog_updates_with_fetcher(
        &self,
        fetch_text: &dyn Fn(&str) -> Result<String, String>,
    ) -> Result<EnsemblCatalogUpdatePreview, String> {
        let catalog_path = self.catalog_origin_label().to_string();
        let mut grouped: HashMap<
            String,
            Vec<(String, GenomeCatalogEntry, EnsemblCatalogTemplate)>,
        > = HashMap::new();
        for (genome_id, entry) in &self.entries {
            if let Some(template) = ensembl_template_metadata(entry) {
                grouped
                    .entry(template_group_key(&template))
                    .or_default()
                    .push((genome_id.clone(), entry.clone(), template));
            }
        }

        let mut collection_latest_releases: HashMap<String, u32> = HashMap::new();
        let mut updates: Vec<EnsemblCatalogUpdatePlanItem> = vec![];
        let mut unchanged_entries: Vec<String> = vec![];
        let mut skipped_entries: Vec<String> = vec![];
        let mut warnings: Vec<String> = vec![];

        let mut group_keys: Vec<String> = grouped.keys().cloned().collect();
        group_keys.sort_unstable();
        for group_key in group_keys {
            let mut rows = grouped.remove(&group_key).unwrap_or_default();
            rows.sort_by(|left, right| {
                right
                    .2
                    .release
                    .cmp(&left.2.release)
                    .then_with(|| left.0.cmp(&right.0))
            });
            let Some((source_genome_id, source_entry, template)) = rows.into_iter().next() else {
                continue;
            };
            let collection_latest = collection_latest_releases
                .entry(template.collection.clone())
                .or_insert_with(|| {
                    fetch_ensembl_collection_latest_release(&template.collection, fetch_text)
                        .unwrap_or(template.release)
                });
            let resolved_current = resolve_current_ensembl_remote_entry(&template, fetch_text)?;
            if resolved_current.release < template.release {
                warnings.push(format!(
                    "{}: current species listing returned release {} which is older than pinned release {}",
                    source_genome_id, resolved_current.release, template.release
                ));
            }
            if *collection_latest > resolved_current.release {
                warnings.push(format!(
                    "{}: collection latest release is {} but current species files resolve to {}",
                    source_genome_id, *collection_latest, resolved_current.release
                ));
            }
            let target_genome_id = rewrite_ensembl_catalog_key_release(
                &source_genome_id,
                &template,
                resolved_current.release,
            )?;
            let current_target_entry = self.entries.get(&target_genome_id).cloned();
            let old_sequence_remote = current_target_entry
                .as_ref()
                .and_then(|entry| entry.sequence_remote.clone())
                .or_else(|| source_entry.sequence_remote.clone())
                .unwrap_or_default();
            let old_annotations_remote = current_target_entry
                .as_ref()
                .and_then(|entry| entry.annotations_remote.clone())
                .or_else(|| source_entry.annotations_remote.clone())
                .unwrap_or_default();
            let refreshed_entry = build_updated_ensembl_catalog_entry(
                current_target_entry.as_ref().unwrap_or(&source_entry),
                &template,
                resolved_current.release,
                &target_genome_id,
                &resolved_current.sequence_remote,
                &resolved_current.annotations_remote,
            );
            let unchanged = old_sequence_remote == resolved_current.sequence_remote
                && old_annotations_remote == resolved_current.annotations_remote
                && target_genome_id == source_genome_id
                && current_target_entry
                    .as_ref()
                    .and_then(|entry| entry.ensembl_template.as_ref())
                    .map(|meta| meta.release == resolved_current.release)
                    .unwrap_or(template.release == resolved_current.release);
            if unchanged {
                unchanged_entries.push(source_genome_id.clone());
                continue;
            }
            let action = if target_genome_id == source_genome_id {
                "refresh_existing_release"
            } else if self.entries.contains_key(&target_genome_id) {
                "refresh_newest_release"
            } else {
                "add_new_release"
            };
            if !has_non_empty(&refreshed_entry.sequence_remote)
                || !has_non_empty(&refreshed_entry.annotations_remote)
            {
                skipped_entries.push(format!(
                    "{}: missing derived Ensembl remote URLs for target '{}'",
                    source_genome_id, target_genome_id
                ));
                continue;
            }
            updates.push(EnsemblCatalogUpdatePlanItem {
                template_key: group_key.clone(),
                source_genome_id,
                target_genome_id,
                collection: template.collection.clone(),
                old_release: template.release,
                new_release: resolved_current.release,
                action: action.to_string(),
                old_sequence_remote,
                new_sequence_remote: resolved_current.sequence_remote,
                old_annotations_remote,
                new_annotations_remote: resolved_current.annotations_remote,
            });
        }

        updates.sort_by(|left, right| left.target_genome_id.cmp(&right.target_genome_id));
        unchanged_entries.sort_unstable();
        skipped_entries.sort_unstable();
        warnings.sort_unstable();

        Ok(EnsemblCatalogUpdatePreview {
            catalog_path,
            writable_catalog: self.catalog_file_is_writable(),
            collection_latest_releases,
            updates,
            unchanged_entries,
            skipped_entries,
            warnings,
        })
    }

    fn apply_ensembl_catalog_updates_with_fetcher(
        &self,
        output_catalog_path: Option<&str>,
        fetch_text: &dyn Fn(&str) -> Result<String, String>,
    ) -> Result<EnsemblCatalogUpdateReport, String> {
        let source_path = self.catalog_path().ok_or_else(|| {
            "This genome catalog is not backed by a writable JSON file path".to_string()
        })?;
        let output_path = resolve_catalog_output_path(source_path, output_catalog_path)?;
        let preview = self.preview_ensembl_catalog_updates_with_fetcher(fetch_text)?;
        let mut next_entries = self.entries.clone();
        for update in &preview.updates {
            let source_entry = self
                .entries
                .get(&update.source_genome_id)
                .ok_or_else(|| {
                    format!(
                        "Could not find source genome '{}' while applying Ensembl catalog update",
                        update.source_genome_id
                    )
                })?
                .clone();
            let template = ensembl_template_metadata(&source_entry).ok_or_else(|| {
                format!(
                    "Genome '{}' no longer has Ensembl template metadata",
                    update.source_genome_id
                )
            })?;
            let base_entry = next_entries
                .get(&update.target_genome_id)
                .cloned()
                .unwrap_or(source_entry);
            let refreshed_entry = build_updated_ensembl_catalog_entry(
                &base_entry,
                &template,
                update.new_release,
                &update.target_genome_id,
                &update.new_sequence_remote,
                &update.new_annotations_remote,
            );
            next_entries.insert(update.target_genome_id.clone(), refreshed_entry);
        }
        write_catalog_entries_to_path(
            &output_path,
            &next_entries,
            output_catalog_path.is_none(),
            Some(source_path),
        )?;
        Ok(EnsemblCatalogUpdateReport {
            catalog_path: source_path.display().to_string(),
            output_catalog_path: output_path.display().to_string(),
            wrote_catalog: true,
            collection_latest_releases: preview.collection_latest_releases,
            updates: preview.updates,
            unchanged_entries: preview.unchanged_entries,
            skipped_entries: preview.skipped_entries,
            warnings: preview.warnings,
        })
    }

    /// Resolve concrete sequence/annotation sources for one genome entry.
    ///
    /// The returned plan captures normalized source paths/URLs, inferred source
    /// types, and optional physical metadata (length/mass) including estimated
    /// molecular mass when only nucleotide length is available.
    pub fn source_plan(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<GenomeSourcePlan, String> {
        let entry = self.entry(genome_id)?;
        let sequence = self.resolve_source_with_type(
            genome_id,
            "sequence",
            entry.sequence_local.as_ref(),
            entry.sequence_remote.as_ref(),
            entry,
        )?;
        let annotation = self.resolve_source_with_type(
            genome_id,
            "annotation",
            entry.annotations_local.as_ref(),
            entry.annotations_remote.as_ref(),
            entry,
        )?;
        let nucleotide_length_bp = entry
            .nucleotide_length_bp
            .or_else(|| self.prepared_sequence_length_bp(genome_id, entry, cache_dir_override));
        let (molecular_mass_da, molecular_mass_source) =
            if let Some(mass_da) = entry.molecular_mass_da {
                (Some(mass_da), Some("catalog".to_string()))
            } else if let Some(length_bp) = nucleotide_length_bp {
                (
                    estimate_double_stranded_dna_mass_da(length_bp),
                    Some("estimated_from_nucleotide_length".to_string()),
                )
            } else {
                (None, None)
            };
        Ok(GenomeSourcePlan {
            sequence_source_type: source_type_label(sequence.source_type).to_string(),
            annotation_source_type: source_type_label(annotation.source_type).to_string(),
            sequence_source: sequence.source,
            annotation_source: annotation.source,
            nucleotide_length_bp,
            molecular_mass_da,
            molecular_mass_source,
        })
    }

    fn prepared_sequence_length_bp(
        &self,
        genome_id: &str,
        entry: &GenomeCatalogEntry,
        cache_dir_override: Option<&str>,
    ) -> Option<usize> {
        let install_dir = self.install_dir(genome_id, entry, cache_dir_override);
        let manifest_path = install_dir.join("manifest.json");
        if !manifest_path.exists() {
            return None;
        }
        let manifest = Self::load_manifest(&manifest_path).ok()?;
        let index = load_fasta_index(Path::new(&manifest.fasta_index_path)).ok()?;
        let total_bp = index
            .values()
            .fold(0u128, |acc, entry| acc.saturating_add(entry.length as u128));
        usize::try_from(total_bp).ok()
    }

    /// Return whether a prepared install appears complete for this genome id.
    ///
    /// This is a lightweight readiness check: the manifest must exist, required
    /// files must validate, and the gene index must be present.
    pub fn is_prepared(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<bool, String> {
        let entry = self.entry(genome_id)?;
        let install_dir = self.install_dir(genome_id, entry, cache_dir_override);
        let manifest_path = install_dir.join("manifest.json");
        if !manifest_path.exists() {
            return Ok(false);
        }
        let manifest = Self::load_manifest(&manifest_path)?;
        if Self::validate_manifest_files(&manifest).is_err() {
            return Ok(false);
        }
        let gene_index_path = manifest
            .gene_index_path
            .as_ref()
            .map(PathBuf::from)
            .unwrap_or_else(|| install_dir.join("genes.json"));
        Ok(gene_index_path.exists())
    }

    /// Inspect any persisted live/failed prepare activity marker for this genome.
    ///
    /// Returns `Ok(None)` when no prepare-activity marker exists.
    pub fn inspect_prepare_activity_status(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<Option<PrepareGenomeActivityStatus>, String> {
        let entry = self.entry(genome_id)?;
        let install_dir = self.install_dir(genome_id, entry, cache_dir_override);
        let status_path = prepare_activity_status_path(&install_dir);
        let lock_path = prepare_activity_lock_path(&install_dir);
        inspect_prepare_activity_status_paths(&status_path, &lock_path)
    }

    /// Inspect persisted prepare activity markers for every catalog entry.
    ///
    /// This is a read-only observation helper for runtime-status surfaces. It
    /// reuses the existing per-install activity files and does not create a new
    /// global activity ledger.
    pub fn inspect_all_prepare_activity_statuses(
        &self,
        cache_dir_override: Option<&str>,
    ) -> Result<Vec<PrepareGenomeActivityStatus>, String> {
        let mut statuses = Vec::new();
        for genome_id in self.list_genomes() {
            if let Some(status) =
                self.inspect_prepare_activity_status(&genome_id, cache_dir_override)?
            {
                statuses.push(status);
            }
        }
        statuses.sort_by(|left, right| {
            left.genome_id
                .cmp(&right.genome_id)
                .then(left.status_path.cmp(&right.status_path))
        });
        Ok(statuses)
    }

    /// Prepare or import one sequence-only BLAST resource from its catalog
    /// entry.
    ///
    /// This is the first-class route for whole-cDNA collections. It resolves
    /// `sequence_local` or `sequence_remote`, copies/decompresses that source,
    /// builds a nucleotide BLAST database, and persists a dedicated resource
    /// manifest. It intentionally does not manufacture genome annotation
    /// artifacts.
    pub fn prepare_blast_sequence_resource(
        &self,
        resource_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<PrepareBlastSequenceResourceReport, String> {
        self.prepare_blast_sequence_resource_with_options(resource_id, cache_dir_override, false)
    }

    /// Prepare a sequence-only BLAST resource, optionally allowing replacement
    /// of an existing content-bound database after explicit caller review.
    pub fn prepare_blast_sequence_resource_with_options(
        &self,
        resource_id: &str,
        cache_dir_override: Option<&str>,
        force_rebuild: bool,
    ) -> Result<PrepareBlastSequenceResourceReport, String> {
        let resolved_resource_id = self.resolve_entry_key(resource_id)?;
        let entry = self.entry(&resolved_resource_id)?;
        let index_kind = entry.blast_index_kind.ok_or_else(|| {
            format!(
                "Catalog entry '{}' does not declare blast_index_kind; set it to 'transcriptome_cdna' for a whole-cDNA resource",
                resolved_resource_id
            )
        })?;
        if index_kind != BlastDatabaseIndexKind::TranscriptomeCdna {
            return Err(format!(
                "Catalog entry '{}' declares blast_index_kind='{}'; prepare-blast-resource currently accepts transcriptome_cdna resources",
                resolved_resource_id,
                index_kind.as_str()
            ));
        }

        let sequence_resolution = self.resolve_source_with_type(
            &resolved_resource_id,
            "sequence",
            entry.sequence_local.as_ref(),
            entry.sequence_remote.as_ref(),
            entry,
        )?;
        let install_dir = self.install_dir(&resolved_resource_id, entry, cache_dir_override);
        fs::create_dir_all(&install_dir).map_err(|error| {
            format!(
                "Could not create BLAST resource cache dir '{}': {error}",
                install_dir.display()
            )
        })?;
        let manifest_path = install_dir.join(BLAST_SEQUENCE_RESOURCE_MANIFEST_FILE);
        let existing_manifest = manifest_path
            .exists()
            .then(|| Self::load_blast_sequence_resource_manifest(&manifest_path))
            .transpose()?;
        let source_matches = existing_manifest
            .as_ref()
            .map(|manifest| {
                sources_equivalent(&manifest.sequence_source, &sequence_resolution.source)
                    && manifest.index_kind == index_kind
            })
            .unwrap_or(false);
        let sequence_path = existing_manifest
            .as_ref()
            .filter(|_| source_matches)
            .map(|manifest| PathBuf::from(&manifest.sequence_path))
            .unwrap_or_else(|| install_dir.join("blast-resource.fa"));
        let blast_prefix_path = existing_manifest
            .as_ref()
            .filter(|_| source_matches)
            .map(|manifest| PathBuf::from(&manifest.blast_db_prefix))
            .unwrap_or_else(|| install_dir.join("blastdb").join("resource"));
        let subject_annotation_index_path = existing_manifest
            .as_ref()
            .filter(|_| source_matches)
            .and_then(|manifest| manifest.subject_annotation_index_path.as_deref())
            .map(PathBuf::from)
            .unwrap_or_else(|| install_dir.join(BLAST_SUBJECT_ANNOTATION_INDEX_FILE));
        let reuse_sequence = source_matches && non_empty_regular_file_exists(&sequence_path);

        if !force_rebuild && let Some(manifest) = existing_manifest.as_ref() {
            let protected_index_files =
                collect_blast_index_files(Path::new(&manifest.blast_db_prefix));
            if is_blast_index_ready(&protected_index_files) {
                if let Some(expected_fingerprint) = manifest.blast_content_fingerprint.as_deref() {
                    let observed_fingerprint =
                        blast_index_content_fingerprint(&protected_index_files)?;
                    if observed_fingerprint != expected_fingerprint {
                        return Err(format!(
                            "Prepared BLAST resource '{}' changed at its content-bound database prefix (expected '{}', observed '{}'); refusing to accept or rebuild it implicitly. Use genomes adopt-blast-resource only after independently reviewing the replacement identity, or --force-rebuild when GENtle should replace it",
                            resolved_resource_id, expected_fingerprint, observed_fingerprint
                        ));
                    }
                    if manifest
                        .blast_fingerprint_algorithm
                        .as_deref()
                        .is_some_and(|algorithm| algorithm != BLAST_FINGERPRINT_ALGORITHM)
                    {
                        return Err(format!(
                            "Prepared BLAST resource '{}' records unsupported fingerprint algorithm '{}'; refusing to rebind the database implicitly",
                            resolved_resource_id,
                            manifest
                                .blast_fingerprint_algorithm
                                .as_deref()
                                .unwrap_or("missing")
                        ));
                    }
                }
                if !reuse_sequence {
                    return Err(format!(
                        "Prepared BLAST resource '{}' has an existing ready database whose declared sequence source or prepared FASTA changed; refusing to delete or rebuild it. Use genomes adopt-blast-resource to repair metadata for the existing database, or repeat prepare-blast-resource with --force-rebuild only when replacement is intentional",
                        resolved_resource_id
                    ));
                }
            }
        }

        if !reuse_sequence {
            materialize_source_with_progress(
                &sequence_resolution.source,
                &sequence_path,
                |_done, _total| true,
            )?;
        }
        if !reuse_sequence || force_rebuild {
            for index_path in collect_blast_index_files(&blast_prefix_path) {
                remove_optional_file(&index_path, "stale BLAST resource index")?;
            }
        }

        let (sequence_sha1, subject_annotation_index_sha1, converted_from_genbank) =
            ensure_blast_subject_annotation_index(
                &resolved_resource_id,
                &sequence_path,
                &subject_annotation_index_path,
            )?;
        if converted_from_genbank {
            for index_path in collect_blast_index_files(&blast_prefix_path) {
                remove_optional_file(
                    &index_path,
                    "BLAST index predating GenBank-to-FASTA conversion",
                )?;
            }
        }
        let blast_outcome = ensure_blast_index(&sequence_path, &blast_prefix_path);
        let masking = entry
            .blast_masking
            .clone()
            .unwrap_or_else(|| "source_fasta_as_prepared".to_string());
        let mut manifest = BlastSequenceResourceManifest {
            schema: BLAST_SEQUENCE_RESOURCE_MANIFEST_SCHEMA.to_string(),
            resource_id: resolved_resource_id.clone(),
            sequence_source: sequence_resolution.source.clone(),
            sequence_source_type: Some(
                source_type_label(sequence_resolution.source_type).to_string(),
            ),
            sequence_sha1: Some(sequence_sha1.clone()),
            sequence_path: canonical_or_display(&sequence_path),
            blast_db_prefix: canonical_or_display(&blast_prefix_path),
            blast_index_executable: blast_outcome.executable.clone(),
            blast_indexed_at_unix_ms: blast_outcome.ready.then_some(now_unix_ms()),
            blast_content_fingerprint: None,
            blast_fingerprint_algorithm: None,
            index_kind,
            masking: masking.clone(),
            reference_name: entry.reference_name.clone(),
            reference_release: entry.reference_release.clone(),
            subject_annotation_index_path: Some(canonical_or_display(
                &subject_annotation_index_path,
            )),
            subject_annotation_index_sha1: Some(subject_annotation_index_sha1.clone()),
            installed_at_unix_ms: now_unix_ms(),
        };
        let inspection = inspect_blast_database_resource_prefix(
            &resolved_resource_id,
            entry,
            &manifest,
            &blast_prefix_path,
        );
        manifest.blast_content_fingerprint = inspection.content_fingerprint.clone();
        manifest.blast_fingerprint_algorithm =
            (!inspection.fingerprint_algorithm.trim().is_empty())
                .then(|| inspection.fingerprint_algorithm.clone());
        Self::write_blast_sequence_resource_manifest(&manifest_path, &manifest)?;

        Ok(PrepareBlastSequenceResourceReport {
            schema: PREPARE_BLAST_SEQUENCE_RESOURCE_SCHEMA.to_string(),
            resource_id: resolved_resource_id,
            reused_existing: reuse_sequence
                && !force_rebuild
                && !converted_from_genbank
                && blast_outcome.ready,
            sequence_source: sequence_resolution.source,
            sequence_source_type: source_type_label(sequence_resolution.source_type).to_string(),
            sequence_path: canonical_or_display(&sequence_path),
            sequence_sha1: Some(sequence_sha1),
            blast_db_prefix: canonical_or_display(&blast_prefix_path),
            blast_index_ready: blast_outcome.ready,
            index_kind,
            masking,
            reference_name: manifest.reference_name,
            reference_release: manifest.reference_release,
            subject_annotation_index_path: manifest.subject_annotation_index_path,
            subject_annotation_index_sha1: manifest.subject_annotation_index_sha1,
            inspection,
            warnings: {
                let mut warnings = blast_outcome.warnings;
                if converted_from_genbank {
                    warnings.push(
                        "Converted sequence-bearing GenBank records to the prepared BLAST FASTA while retaining record annotations in the subject sidecar."
                            .to_string(),
                    );
                }
                warnings
            },
        })
    }

    /// Bind corrected catalog metadata to an existing BLAST database without
    /// rebuilding, deleting, or otherwise modifying its index files.
    #[allow(clippy::too_many_arguments)]
    pub fn adopt_blast_sequence_resource(
        &self,
        resource_id: &str,
        sequence_path: &str,
        blast_db_prefix: &str,
        expected_content_fingerprint: &str,
        expected_sequence_sha1: Option<&str>,
        verify_source_identities: bool,
        cache_dir_override: Option<&str>,
    ) -> Result<BlastResourceAdoptionReport, String> {
        let resolved_resource_id = self.resolve_entry_key(resource_id)?;
        let entry = self.entry(&resolved_resource_id)?;
        let index_kind = entry.blast_index_kind.ok_or_else(|| {
            format!(
                "Catalog entry '{}' does not declare blast_index_kind='transcriptome_cdna'",
                resolved_resource_id
            )
        })?;
        if index_kind != BlastDatabaseIndexKind::TranscriptomeCdna {
            return Err(format!(
                "Catalog entry '{}' declares blast_index_kind='{}'; adopt-blast-resource currently accepts transcriptome_cdna resources",
                resolved_resource_id,
                index_kind.as_str()
            ));
        }
        let reference_name = entry
            .reference_name
            .as_deref()
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .ok_or_else(|| {
                format!(
                    "Catalog entry '{}' must declare reference_name before adoption",
                    resolved_resource_id
                )
            })?
            .to_string();
        let reference_release = entry
            .reference_release
            .as_deref()
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .ok_or_else(|| {
                format!(
                    "Catalog entry '{}' must declare reference_release before adoption",
                    resolved_resource_id
                )
            })?
            .to_string();
        let masking = entry
            .blast_masking
            .as_deref()
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .ok_or_else(|| {
                format!(
                    "Catalog entry '{}' must declare blast_masking before adoption",
                    resolved_resource_id
                )
            })?
            .to_string();
        let sequence_resolution = self.resolve_source_with_type(
            &resolved_resource_id,
            "sequence",
            entry.sequence_local.as_ref(),
            entry.sequence_remote.as_ref(),
            entry,
        )?;

        let sequence_path = PathBuf::from(sequence_path.trim());
        if !non_empty_regular_file_exists(&sequence_path) {
            return Err(format!(
                "Prepared sequence '{}' is missing, empty, or not a regular file",
                sequence_path.display()
            ));
        }
        let blast_prefix_path = PathBuf::from(blast_db_prefix.trim());
        let expected_content_fingerprint = expected_content_fingerprint.trim();
        if expected_content_fingerprint.is_empty() {
            return Err(
                "adopt-blast-resource requires a non-empty expected content fingerprint"
                    .to_string(),
            );
        }

        let initial_inspection = inspect_blast_database_prefix_with_metadata(
            &resolved_resource_id,
            entry,
            index_kind,
            Some(&masking),
            Some(&reference_name),
            Some(&reference_release),
            &blast_prefix_path,
        );
        if initial_inspection.validation_status != "valid" {
            return Err(format!(
                "BLAST database '{}' is not valid (status='{}'); adoption wrote no manifest",
                blast_prefix_path.display(),
                initial_inspection.validation_status
            ));
        }
        let observed_content_fingerprint = initial_inspection
            .content_fingerprint
            .as_deref()
            .ok_or_else(|| {
                format!(
                    "BLAST database '{}' has no observable content fingerprint",
                    blast_prefix_path.display()
                )
            })?;
        if observed_content_fingerprint != expected_content_fingerprint {
            return Err(format!(
                "BLAST database fingerprint mismatch for '{}': expected '{}', observed '{}'; adoption wrote no manifest",
                resolved_resource_id, expected_content_fingerprint, observed_content_fingerprint
            ));
        }

        let sequence_sha1 = compute_file_sha1(&sequence_path)?.ok_or_else(|| {
            format!(
                "Could not fingerprint prepared sequence '{}'",
                sequence_path.display()
            )
        })?;
        let expected_sequence_sha1 = expected_sequence_sha1
            .map(str::trim)
            .filter(|value| !value.is_empty());
        if let Some(expected) = expected_sequence_sha1 {
            let expected = expected.strip_prefix("sha1:").unwrap_or(expected);
            if sequence_sha1 != expected {
                return Err(format!(
                    "Prepared sequence SHA-1 mismatch for '{}': expected '{}', observed '{}'; adoption wrote no manifest",
                    resolved_resource_id, expected, sequence_sha1
                ));
            }
        }

        let (source_to_database_link_status, source_to_database_link_method) =
            if verify_source_identities {
                verify_blast_resource_accession_lengths(&sequence_path, &blast_prefix_path)?;
                ("verified".to_string(), "accession_length_set".to_string())
            } else {
                (
                    "attested".to_string(),
                    "operator_adoption_attestation".to_string(),
                )
            };

        let install_dir = self.install_dir(&resolved_resource_id, entry, cache_dir_override);
        fs::create_dir_all(&install_dir).map_err(|error| {
            format!(
                "Could not create BLAST resource cache dir '{}': {error}",
                install_dir.display()
            )
        })?;
        let manifest_path = install_dir.join(BLAST_SEQUENCE_RESOURCE_MANIFEST_FILE);
        let legacy_manifest_preserved = install_dir.join("manifest.json").exists();
        let subject_annotation_index_path = install_dir.join(BLAST_SUBJECT_ANNOTATION_INDEX_FILE);
        let subject_annotation_index_sha1 = write_blast_subject_annotation_index_from_fasta(
            &resolved_resource_id,
            &sequence_path,
            &sequence_sha1,
            &subject_annotation_index_path,
        )?;

        let manifest = BlastSequenceResourceManifest {
            schema: BLAST_SEQUENCE_RESOURCE_MANIFEST_SCHEMA.to_string(),
            resource_id: resolved_resource_id.clone(),
            sequence_source: sequence_resolution.source.clone(),
            sequence_source_type: Some(
                source_type_label(sequence_resolution.source_type).to_string(),
            ),
            sequence_sha1: Some(sequence_sha1.clone()),
            sequence_path: canonical_or_display(&sequence_path),
            blast_db_prefix: canonical_or_display(&blast_prefix_path),
            // Adoption observes an existing database; it does not know which
            // makeblastdb executable originally created it.
            blast_index_executable: None,
            blast_indexed_at_unix_ms: None,
            blast_content_fingerprint: Some(observed_content_fingerprint.to_string()),
            blast_fingerprint_algorithm: Some(initial_inspection.fingerprint_algorithm.clone()),
            index_kind,
            masking: masking.clone(),
            reference_name: Some(reference_name.clone()),
            reference_release: Some(reference_release.clone()),
            subject_annotation_index_path: Some(canonical_or_display(
                &subject_annotation_index_path,
            )),
            subject_annotation_index_sha1: Some(subject_annotation_index_sha1.clone()),
            installed_at_unix_ms: now_unix_ms(),
        };
        let inspection = inspect_blast_database_resource_prefix(
            &resolved_resource_id,
            entry,
            &manifest,
            &blast_prefix_path,
        );
        if inspection.validation_status != "valid"
            || inspection.content_fingerprint.as_deref() != Some(expected_content_fingerprint)
            || inspection.subject_annotation_status != "ready"
        {
            return Err(format!(
                "Adopted BLAST resource '{}' failed final validation (database='{}', annotations='{}'); manifest was not written",
                resolved_resource_id,
                inspection.validation_status,
                inspection.subject_annotation_status
            ));
        }
        Self::write_blast_sequence_resource_manifest(&manifest_path, &manifest)?;

        let mut warnings = vec![];
        if source_to_database_link_status == "attested" {
            warnings.push(
                "The catalog source-to-database link is operator-attested; accession/length identity comparison was not requested. The database fingerprint was matched and the prepared FASTA SHA-1 was recorded separately."
                    .to_string(),
            );
        }
        if expected_sequence_sha1.is_none() {
            warnings.push(
                "The prepared FASTA SHA-1 was recorded but no expected SHA-1 was supplied; prepared_sequence_verified is false."
                    .to_string(),
            );
        }
        Ok(BlastResourceAdoptionReport {
            schema: BLAST_RESOURCE_ADOPTION_SCHEMA.to_string(),
            resource_id: resolved_resource_id,
            sequence_source: sequence_resolution.source,
            sequence_source_type: source_type_label(sequence_resolution.source_type).to_string(),
            sequence_path: manifest.sequence_path,
            blast_db_prefix: manifest.blast_db_prefix,
            index_kind,
            masking,
            reference_name,
            reference_release,
            manifest_path: canonical_or_display(&manifest_path),
            legacy_manifest_preserved,
            subject_annotation_index_path: canonical_or_display(&subject_annotation_index_path),
            subject_annotation_index_sha1,
            verification: BlastResourceAdoptionVerification {
                database_content_verified: true,
                database_content_fingerprint: expected_content_fingerprint.to_string(),
                database_fingerprint_algorithm: initial_inspection.fingerprint_algorithm,
                prepared_sequence_verified: expected_sequence_sha1.is_some(),
                prepared_sequence_sha1: sequence_sha1,
                source_to_database_link_status,
                source_to_database_link_method,
            },
            inspection,
            warnings,
        })
    }

    /// Inspect a prepared sequence-only BLAST resource without treating it as
    /// a genome annotation install.
    pub fn inspect_blast_sequence_resource(
        &self,
        resource_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<Option<BlastDatabaseInspectionReport>, String> {
        let resolved_resource_id = self.resolve_entry_key(resource_id)?;
        let entry = self.entry(&resolved_resource_id)?;
        let install_dir = self.install_dir(&resolved_resource_id, entry, cache_dir_override);
        let manifest_path = install_dir.join(BLAST_SEQUENCE_RESOURCE_MANIFEST_FILE);
        if !manifest_path.exists() {
            return Ok(None);
        }
        let manifest = Self::load_blast_sequence_resource_manifest(&manifest_path)?;
        Self::validate_blast_sequence_resource_manifest(&manifest)?;
        Ok(Some(inspect_blast_database_resource_prefix(
            &resolved_resource_id,
            entry,
            &manifest,
            Path::new(&manifest.blast_db_prefix),
        )))
    }

    /// Load fingerprint-validated descriptive annotations for prepared BLAST
    /// subjects. Ensembl transcripts use the version-independent stable id as
    /// their key; other records use the full prepared subject id.
    pub(crate) fn blast_subject_annotation_lookup(
        &self,
        resource_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<BTreeMap<String, BlastSubjectAnnotation>, String> {
        let resolved_resource_id = self.resolve_entry_key(resource_id)?;
        let entry = self.entry(&resolved_resource_id)?;
        let install_dir = self.install_dir(&resolved_resource_id, entry, cache_dir_override);
        let manifest_path = install_dir.join(BLAST_SEQUENCE_RESOURCE_MANIFEST_FILE);
        if !manifest_path.exists() {
            return Ok(BTreeMap::new());
        }
        let manifest = Self::load_blast_sequence_resource_manifest(&manifest_path)?;
        let Some(index_path) = manifest.subject_annotation_index_path.as_deref() else {
            return Ok(BTreeMap::new());
        };
        let index_path = Path::new(index_path);
        let index = load_blast_subject_annotation_index(index_path)?;
        if Some(index.sequence_sha1.as_str()) != manifest.sequence_sha1.as_deref() {
            return Err(format!(
                "BLAST subject annotation index '{}' is stale for resource '{}'; use genomes adopt-blast-resource to regenerate metadata for an existing content-bound database, or prepare-blast-resource only when rebuilding is intended",
                index_path.display(),
                resolved_resource_id
            ));
        }
        if let Some(expected_sha1) = manifest.subject_annotation_index_sha1.as_deref() {
            let observed_sha1 = import_trace::measure_result(ImportPhase::AnnotationHash, || {
                compute_file_sha1(index_path)
            })?
            .ok_or_else(|| {
                format!(
                    "Could not fingerprint BLAST subject annotation index '{}'",
                    index_path.display()
                )
            })?;
            if observed_sha1 != expected_sha1 {
                return Err(format!(
                    "BLAST subject annotation index '{}' fingerprint does not match its prepared-resource manifest",
                    index_path.display()
                ));
            }
        }
        let mut lookup = BTreeMap::new();
        for annotation in index.records {
            let lookup_id = annotation
                .transcript_stable_id
                .clone()
                .unwrap_or_else(|| annotation.record_id.clone());
            lookup.entry(lookup_id).or_insert(annotation);
        }
        Ok(lookup)
    }

    /// Validate and identify the BLAST component of one prepared genome.
    ///
    /// This deliberately ignores the age/status of the encompassing prepare
    /// activity: a database that `blastdbcmd` can inspect remains usable even
    /// when an earlier prepare activity record is stale.
    pub fn inspect_blast_database(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<Option<BlastDatabaseInspectionReport>, String> {
        let resolved_genome_id = self.resolve_entry_key(genome_id)?;
        let entry = self.entry(&resolved_genome_id)?;
        let install_dir = self.install_dir(&resolved_genome_id, entry, cache_dir_override);
        let resource_manifest_path = install_dir.join(BLAST_SEQUENCE_RESOURCE_MANIFEST_FILE);
        if resource_manifest_path.exists() {
            let manifest = Self::load_blast_sequence_resource_manifest(&resource_manifest_path)?;
            Self::validate_blast_sequence_resource_manifest(&manifest)?;
            return Ok(Some(inspect_blast_database_resource_prefix(
                &resolved_genome_id,
                entry,
                &manifest,
                Path::new(&manifest.blast_db_prefix),
            )));
        }
        let manifest_path = install_dir.join("manifest.json");
        if !manifest_path.exists() {
            return Ok(None);
        }
        let manifest = Self::load_manifest(&manifest_path)?;
        let prefix = manifest
            .blast_db_prefix
            .as_deref()
            .map(PathBuf::from)
            .unwrap_or_else(|| default_blast_db_prefix(&install_dir));
        Ok(Some(inspect_blast_database_prefix(
            &resolved_genome_id,
            entry,
            &manifest,
            &prefix,
        )))
    }

    /// Inspect prepared-install metadata and filesystem state.
    ///
    /// Returns `Ok(None)` when no install manifest exists yet.
    pub fn inspect_prepared_genome(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<Option<PreparedGenomeInspection>, String> {
        let entry = self.entry(genome_id)?;
        let install_dir = self.install_dir(genome_id, entry, cache_dir_override);
        let manifest_path = install_dir.join("manifest.json");
        if !manifest_path.exists() {
            return Ok(None);
        }
        let manifest = Self::load_manifest(&manifest_path)?;
        let gene_index_path = manifest
            .gene_index_path
            .as_ref()
            .map(PathBuf::from)
            .unwrap_or_else(|| install_dir.join("genes.json"));
        let transcript_index_path = manifest
            .transcript_index_path
            .as_ref()
            .map(PathBuf::from)
            .or_else(|| {
                (!is_genbank_annotation_path(Path::new(&manifest.annotation_path))
                    && !is_xml_annotation_path(Path::new(&manifest.annotation_path)))
                .then(|| install_dir.join("transcripts.json"))
            });
        let sequence_path = PathBuf::from(&manifest.sequence_path);
        let annotation_path = PathBuf::from(&manifest.annotation_path);
        let fasta_index_path = PathBuf::from(&manifest.fasta_index_path);
        let blast_db_prefix_path = manifest
            .blast_db_prefix
            .as_deref()
            .map(PathBuf::from)
            .or_else(|| Some(default_blast_db_prefix(&install_dir)));
        let blast_db_prefix = manifest.blast_db_prefix.clone().or_else(|| {
            blast_db_prefix_path
                .as_ref()
                .map(|p| canonical_or_display(p))
        });
        let blast_index_files = blast_db_prefix_path
            .as_ref()
            .map(|p| collect_blast_index_files(p))
            .unwrap_or_default();

        let sequence_present = sequence_path.exists();
        let annotation_present = annotation_path.exists();
        let fasta_index_ready = fasta_index_path.exists();
        let gene_index_ready = gene_index_path.exists();
        let transcript_index_ready = annotation_present
            && validate_transcript_index_annotation_format(genome_id, &annotation_path).is_ok()
            && transcript_index_path
                .as_ref()
                .is_some_and(|path| path.exists());
        let blast_index_ready = is_blast_index_ready(&blast_index_files);
        let blast_database = Some(inspect_blast_database_prefix(
            genome_id,
            entry,
            &manifest,
            blast_db_prefix_path
                .as_deref()
                .unwrap_or_else(|| Path::new("")),
        ));
        let cache_summary = if fasta_index_ready {
            load_fasta_index(&fasta_index_path)
                .map(|index| summarize_fasta_index(&index))
                .unwrap_or_default()
        } else {
            PreparedSequenceCacheSummary::default()
        };
        let mut sized_paths = vec![
            sequence_path.clone(),
            annotation_path.clone(),
            fasta_index_path.clone(),
            gene_index_path.clone(),
        ];
        if let Some(path) = transcript_index_path.as_ref() {
            sized_paths.push(path.clone());
        }
        let total_size_bytes = sized_paths
            .iter()
            .filter_map(|path| fs::metadata(path).ok())
            .map(|meta| meta.len())
            .sum::<u64>()
            + blast_index_files
                .iter()
                .filter_map(|path| fs::metadata(path).ok())
                .map(|meta| meta.len())
                .sum::<u64>();

        Ok(Some(PreparedGenomeInspection {
            genome_id: genome_id.to_string(),
            install_dir: canonical_or_display(&install_dir),
            manifest_path: canonical_or_display(&manifest_path),
            sequence_source_type: manifest.sequence_source_type.clone().unwrap_or_else(|| {
                classify_source_type_label(&manifest.sequence_source).to_string()
            }),
            annotation_source_type: manifest.annotation_source_type.clone().unwrap_or_else(|| {
                classify_source_type_label(&manifest.annotation_source).to_string()
            }),
            sequence_source: manifest.sequence_source.clone(),
            annotation_source: manifest.annotation_source.clone(),
            sequence_path: manifest.sequence_path.clone(),
            annotation_path: manifest.annotation_path.clone(),
            fasta_index_path: manifest.fasta_index_path.clone(),
            gene_index_path: canonical_or_display(&gene_index_path),
            transcript_index_path: transcript_index_path
                .as_ref()
                .map(|path| canonical_or_display(path)),
            blast_db_prefix,
            blast_index_ready,
            blast_database,
            sequence_sha1: manifest.sequence_sha1.clone(),
            annotation_sha1: manifest.annotation_sha1.clone(),
            sequence_present,
            annotation_present,
            fasta_index_ready,
            gene_index_ready,
            transcript_index_ready,
            total_size_bytes,
            installed_at_unix_ms: manifest.installed_at_unix_ms,
            cached_contig_count: cache_summary.contig_count,
            cached_total_span_bp: cache_summary.total_span_bp,
            cached_longest_contig: cache_summary.longest_contig,
            cached_longest_contig_bp: cache_summary.longest_contig_bp,
            cached_contig_preview: cache_summary.contig_preview,
        }))
    }

    /// Prepare sequence+annotation+indexes once using catalog/default cache.
    ///
    /// Existing prepared artifacts may be reused when the manifest and sources
    /// are still compatible.
    pub fn prepare_genome_once(&self, genome_id: &str) -> Result<PrepareGenomeReport, String> {
        self.prepare_genome_once_with_cache(genome_id, None)
    }

    /// Prepare sequence+annotation+indexes once with an explicit cache override.
    pub fn prepare_genome_once_with_cache(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<PrepareGenomeReport, String> {
        let mut noop = |_p: PrepareGenomeProgress| true;
        self.prepare_genome_once_with_progress(genome_id, cache_dir_override, &mut noop)
    }

    /// Rebuild indexes from already cached local sequence/annotation files
    /// without re-downloading sources.
    pub fn reindex_genome_once(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<PrepareGenomeReport, String> {
        let mut noop = |_p: PrepareGenomeProgress| true;
        self.reindex_genome_once_with_progress(genome_id, cache_dir_override, &mut noop)
    }

    /// Reinstall sequence+annotation+indexes from sources, replacing any stale
    /// prepared files already present in the install dir.
    pub fn reinstall_genome_once(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<PrepareGenomeReport, String> {
        let mut noop = |_p: PrepareGenomeProgress| true;
        self.reinstall_genome_once_with_progress(genome_id, cache_dir_override, &mut noop)
    }

    /// Resolve the conceptual plan for a prepare-or-reuse run.
    ///
    /// This is intended for preflight UIs that want to show which major steps
    /// will happen before execution begins.
    pub fn prepare_genome_plan(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<PrepareGenomePlan, String> {
        self.prepare_genome_plan_with_mode(
            genome_id,
            cache_dir_override,
            PrepareGenomeMode::PrepareOrReuse,
        )
    }

    /// Resolve the conceptual plan for a cached-files-only reindex run.
    pub fn reindex_genome_plan(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<PrepareGenomePlan, String> {
        self.prepare_genome_plan_with_mode(
            genome_id,
            cache_dir_override,
            PrepareGenomeMode::ReindexCachedFiles,
        )
    }

    /// Resolve the conceptual plan for a source-refresh run.
    pub fn reinstall_genome_plan(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<PrepareGenomePlan, String> {
        self.prepare_genome_plan_with_mode(
            genome_id,
            cache_dir_override,
            PrepareGenomeMode::RefreshFromSources,
        )
    }

    /// Prepare sequence+annotation+indexes while reporting progress.
    ///
    /// The callback is cooperative: returning `false` requests cancellation.
    pub fn prepare_genome_once_with_progress(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
        on_progress: &mut dyn FnMut(PrepareGenomeProgress) -> bool,
    ) -> Result<PrepareGenomeReport, String> {
        self.prepare_genome_once_with_progress_options(
            genome_id,
            cache_dir_override,
            PrepareGenomeMode::PrepareOrReuse,
            on_progress,
        )
    }

    /// Rebuild indexes from cached local sequence/annotation files while
    /// reporting progress.
    pub fn reindex_genome_once_with_progress(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
        on_progress: &mut dyn FnMut(PrepareGenomeProgress) -> bool,
    ) -> Result<PrepareGenomeReport, String> {
        self.prepare_genome_once_with_progress_options(
            genome_id,
            cache_dir_override,
            PrepareGenomeMode::ReindexCachedFiles,
            on_progress,
        )
    }

    /// Reinstall sequence+annotation+indexes while reporting progress.
    ///
    /// This forces a fresh source materialization and index rebuild instead of
    /// reusing prepared files already present in the install dir.
    pub fn reinstall_genome_once_with_progress(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
        on_progress: &mut dyn FnMut(PrepareGenomeProgress) -> bool,
    ) -> Result<PrepareGenomeReport, String> {
        self.prepare_genome_once_with_progress_options(
            genome_id,
            cache_dir_override,
            PrepareGenomeMode::RefreshFromSources,
            on_progress,
        )
    }

    fn prepare_genome_plan_with_mode(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
        mode: PrepareGenomeMode,
    ) -> Result<PrepareGenomePlan, String> {
        let entry = self.entry(genome_id)?;
        let install_dir = self.install_dir(genome_id, entry, cache_dir_override);
        let manifest_path = install_dir.join("manifest.json");
        let sequence_resolution = self.resolve_source_with_type(
            genome_id,
            "sequence",
            entry.sequence_local.as_ref(),
            entry.sequence_remote.as_ref(),
            entry,
        )?;
        let annotation_resolution = self.resolve_source_with_type(
            genome_id,
            "annotation",
            entry.annotations_local.as_ref(),
            entry.annotations_remote.as_ref(),
            entry,
        )?;
        let sequence_source = sequence_resolution.source.clone();
        let annotation_source = annotation_resolution.source.clone();
        let reindex_from_cached_files = matches!(mode, PrepareGenomeMode::ReindexCachedFiles);
        let mut force_refresh_from_sources = matches!(mode, PrepareGenomeMode::RefreshFromSources);
        let existing_manifest = if manifest_path.exists() {
            Some(Self::load_manifest(&manifest_path)?)
        } else {
            None
        };

        if let Some(manifest) = existing_manifest.as_ref() {
            let sources_drifted = !sources_equivalent(&manifest.sequence_source, &sequence_source)
                || !sources_equivalent(&manifest.annotation_source, &annotation_source);
            if sources_drifted && !reindex_from_cached_files {
                force_refresh_from_sources = true;
            }
            if !force_refresh_from_sources {
                Self::validate_manifest_files(manifest)?;
            }
        } else if reindex_from_cached_files {
            return Err(format!(
                "Genome '{}' is not prepared locally; prepare it once before reindexing cached files",
                genome_id
            ));
        }

        let existing_paths = if force_refresh_from_sources {
            None
        } else {
            existing_manifest.as_ref()
        };
        let sequence_path = existing_paths
            .map(|manifest| PathBuf::from(&manifest.sequence_path))
            .unwrap_or_else(|| install_dir.join("sequence.fa"));
        let annotation_ext = infer_annotation_extension(&annotation_source);
        let annotation_path = existing_paths
            .map(|manifest| PathBuf::from(&manifest.annotation_path))
            .unwrap_or_else(|| install_dir.join(format!("annotation.{annotation_ext}")));
        let fasta_index_path = existing_paths
            .map(|manifest| PathBuf::from(&manifest.fasta_index_path))
            .unwrap_or_else(|| install_dir.join("sequence.fa.fai"));
        let gene_index_path = existing_paths
            .and_then(|manifest| manifest.gene_index_path.as_ref().map(PathBuf::from))
            .unwrap_or_else(|| install_dir.join("genes.json"));
        let blast_prefix_path = existing_paths
            .and_then(|manifest| manifest.blast_db_prefix.as_deref().map(PathBuf::from))
            .unwrap_or_else(|| default_blast_db_prefix(&install_dir));

        let sequence_reused = reindex_from_cached_files
            || (!force_refresh_from_sources && non_empty_regular_file_exists(&sequence_path));
        let annotation_reused = reindex_from_cached_files
            || (!force_refresh_from_sources && non_empty_regular_file_exists(&annotation_path));
        let fasta_index_reused = existing_paths.is_some()
            && !reindex_from_cached_files
            && non_empty_regular_file_exists(&fasta_index_path);
        let gene_index_reused = existing_paths.is_some()
            && !reindex_from_cached_files
            && non_empty_regular_file_exists(&gene_index_path);
        let blast_index_reused = existing_paths.is_some()
            && !reindex_from_cached_files
            && is_blast_index_ready(&collect_blast_index_files(&blast_prefix_path));

        let mut steps: Vec<PrepareGenomePlanStep> = vec![];
        if reindex_from_cached_files {
            steps.push(build_prepare_genome_plan_step(
                PrepareGenomeStepId::ResetIndexes,
                "Remove cached FASTA, gene, and BLAST indexes before rebuilding them",
                false,
            ));
        }
        steps.push(build_prepare_genome_plan_step(
            PrepareGenomeStepId::Sequence,
            if sequence_reused {
                "Reuse the cached local sequence file"
            } else {
                "Download or copy the sequence source into the prepared cache"
            },
            true,
        ));
        steps.push(build_prepare_genome_plan_step(
            PrepareGenomeStepId::Annotation,
            if annotation_reused {
                "Reuse the cached local annotation file"
            } else {
                "Download or copy the annotation source into the prepared cache"
            },
            true,
        ));
        steps.push(build_prepare_genome_plan_step(
            PrepareGenomeStepId::FastaIndex,
            if fasta_index_reused {
                "Reuse the existing FASTA index"
            } else if reindex_from_cached_files {
                "Rebuild the FASTA index from cached sequence data"
            } else {
                "Build the FASTA index from the prepared sequence"
            },
            true,
        ));
        steps.push(build_prepare_genome_plan_step(
            PrepareGenomeStepId::GeneIndex,
            if gene_index_reused {
                "Reuse the existing gene index"
            } else {
                "Build the gene index from the prepared annotation"
            },
            true,
        ));
        if !is_genbank_annotation_path(&annotation_path)
            && !is_xml_annotation_path(&annotation_path)
        {
            steps.push(build_prepare_genome_plan_step(
                PrepareGenomeStepId::TranscriptIndex,
                "Build or reuse the transcript index from the prepared tabular annotation",
                true,
            ));
        }
        steps.push(build_prepare_genome_plan_step(
            PrepareGenomeStepId::BlastIndex,
            if blast_index_reused {
                "Verify the existing BLAST index and rebuild it if needed"
            } else {
                "Build the BLAST index for sequence search"
            },
            false,
        ));

        Ok(PrepareGenomePlan {
            genome_id: genome_id.to_string(),
            steps,
        })
    }

    pub(crate) fn derive_prepare_lifecycle_status(
        prepared: bool,
        activity: Option<&PrepareGenomeActivityStatus>,
    ) -> String {
        match activity {
            Some(activity) => activity.lifecycle_status.clone(),
            None if prepared => "ready".to_string(),
            None => "missing".to_string(),
        }
    }

    fn expected_prepare_paths(
        install_dir: &Path,
        existing_manifest: Option<&GenomeInstallManifest>,
        annotation_source: &str,
        force_refresh_from_sources: bool,
    ) -> PrepareGenomeExpectedPaths {
        let existing_paths = if force_refresh_from_sources {
            None
        } else {
            existing_manifest
        };
        let sequence_path = existing_paths
            .map(|manifest| PathBuf::from(&manifest.sequence_path))
            .unwrap_or_else(|| install_dir.join("sequence.fa"));
        let annotation_ext = infer_annotation_extension(annotation_source);
        let annotation_path = existing_paths
            .map(|manifest| PathBuf::from(&manifest.annotation_path))
            .unwrap_or_else(|| install_dir.join(format!("annotation.{annotation_ext}")));
        let fasta_index_path = existing_paths
            .map(|manifest| PathBuf::from(&manifest.fasta_index_path))
            .unwrap_or_else(|| install_dir.join("sequence.fa.fai"));
        let blast_prefix_path = existing_paths
            .and_then(|manifest| manifest.blast_db_prefix.as_deref().map(PathBuf::from))
            .unwrap_or_else(|| default_blast_db_prefix(install_dir));
        PrepareGenomeExpectedPaths {
            sequence_path,
            annotation_path,
            fasta_index_path,
            blast_prefix_path,
        }
    }

    fn build_running_prepare_report(
        genome_id: &str,
        current_activity: PrepareGenomeActivityStatus,
        expected_paths: &PrepareGenomeExpectedPaths,
        existing_manifest: Option<&GenomeInstallManifest>,
        sequence_source: &str,
        annotation_source: &str,
        sequence_source_type: &str,
        annotation_source_type: &str,
    ) -> PrepareGenomeReport {
        let blast_db_prefix = existing_manifest
            .and_then(|manifest| manifest.blast_db_prefix.clone())
            .or_else(|| Some(canonical_or_display(&expected_paths.blast_prefix_path)));
        let blast_index_executable =
            existing_manifest.and_then(|manifest| manifest.blast_index_executable.clone());
        let blast_index_ready = existing_manifest
            .and_then(|manifest| manifest.blast_indexed_at_unix_ms)
            .is_some();
        PrepareGenomeReport {
            genome_id: genome_id.to_string(),
            lifecycle_status: "running".to_string(),
            reused_existing: false,
            reused_existing_activity: true,
            sequence_path: canonical_or_display(&expected_paths.sequence_path),
            annotation_path: canonical_or_display(&expected_paths.annotation_path),
            fasta_index_path: canonical_or_display(&expected_paths.fasta_index_path),
            sequence_source: Some(sequence_source.to_string()),
            annotation_source: Some(annotation_source.to_string()),
            sequence_source_type: Some(sequence_source_type.to_string()),
            annotation_source_type: Some(annotation_source_type.to_string()),
            blast_db_prefix,
            blast_index_ready,
            blast_index_executable,
            cached_contig_count: 0,
            cached_total_span_bp: 0,
            cached_longest_contig: None,
            cached_longest_contig_bp: None,
            cached_contig_preview: vec![],
            warnings: vec![],
            annotation_parse_report: None,
            current_activity: Some(current_activity),
        }
    }

    fn prepare_genome_once_with_progress_options(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
        mode: PrepareGenomeMode,
        on_progress: &mut dyn FnMut(PrepareGenomeProgress) -> bool,
    ) -> Result<PrepareGenomeReport, String> {
        let entry = self.entry(genome_id)?;
        let install_dir = self.install_dir(genome_id, entry, cache_dir_override);
        let manifest_path = install_dir.join("manifest.json");
        let sequence_resolution = self.resolve_source_with_type(
            genome_id,
            "sequence",
            entry.sequence_local.as_ref(),
            entry.sequence_remote.as_ref(),
            entry,
        )?;
        let annotation_resolution = self.resolve_source_with_type(
            genome_id,
            "annotation",
            entry.annotations_local.as_ref(),
            entry.annotations_remote.as_ref(),
            entry,
        )?;
        let sequence_source = sequence_resolution.source.clone();
        let annotation_source = annotation_resolution.source.clone();
        let reindex_from_cached_files = matches!(mode, PrepareGenomeMode::ReindexCachedFiles);
        let mut force_refresh_from_sources = matches!(mode, PrepareGenomeMode::RefreshFromSources);
        let mut cached_source_drift_warning: Option<String> = None;
        let existing_manifest = if manifest_path.exists() {
            Some(Self::load_manifest(&manifest_path)?)
        } else {
            None
        };

        if let Some(manifest) = existing_manifest.as_ref() {
            let sources_drifted = !sources_equivalent(&manifest.sequence_source, &sequence_source)
                || !sources_equivalent(&manifest.annotation_source, &annotation_source);
            if sources_drifted {
                if reindex_from_cached_files {
                    cached_source_drift_warning = Some(format!(
                        "Prepared cache sources differ from the current catalog entry for '{}'; reindex used the cached local files without deleting or re-downloading them.",
                        genome_id
                    ));
                } else {
                    force_refresh_from_sources = true;
                }
            }
            if !force_refresh_from_sources {
                Self::validate_manifest_files(manifest)?;
            }
        } else if reindex_from_cached_files {
            return Err(format!(
                "Genome '{}' is not prepared locally; prepare it once before reindexing cached files",
                genome_id
            ));
        }
        let expected_paths = Self::expected_prepare_paths(
            &install_dir,
            existing_manifest.as_ref(),
            &annotation_source,
            force_refresh_from_sources,
        );
        let sequence_source_type = if reindex_from_cached_files {
            existing_manifest
                .as_ref()
                .and_then(|manifest| manifest.sequence_source_type.clone())
                .unwrap_or_else(|| source_type_label(sequence_resolution.source_type).to_string())
        } else {
            source_type_label(sequence_resolution.source_type).to_string()
        };
        let annotation_source_type = if reindex_from_cached_files {
            existing_manifest
                .as_ref()
                .and_then(|manifest| manifest.annotation_source_type.clone())
                .unwrap_or_else(|| source_type_label(annotation_resolution.source_type).to_string())
        } else {
            source_type_label(annotation_resolution.source_type).to_string()
        };

        if force_refresh_from_sources {
            reset_genome_install_dir(&install_dir)?;
        }
        fs::create_dir_all(&install_dir).map_err(|e| {
            format!(
                "Could not create genome cache dir '{}': {e}",
                install_dir.display()
            )
        })?;
        let mut activity_tracker =
            match PrepareGenomeActivityTracker::start(&install_dir, genome_id, mode)? {
                PrepareGenomeActivityStart::Acquired(tracker) => tracker,
                PrepareGenomeActivityStart::Running(activity) => {
                    return Ok(Self::build_running_prepare_report(
                        genome_id,
                        activity,
                        &expected_paths,
                        existing_manifest.as_ref(),
                        &sequence_source,
                        &annotation_source,
                        &sequence_source_type,
                        &annotation_source_type,
                    ));
                }
            };
        let runtime_frame = runtime_status_registry().push_with_detail(
            RuntimeStatusFrameKind::ResourcePrepare,
            format!("prepare genome {genome_id}"),
            Some(format!("mode={}", mode.label())),
        );
        let mut tracked_on_progress = |progress: PrepareGenomeProgress| -> bool {
            runtime_frame.update_from_progress(
                progress.phase.clone(),
                progress
                    .step_label
                    .clone()
                    .unwrap_or_else(|| progress.item.clone()),
                progress.bytes_done,
                progress.bytes_total,
                progress.percent,
            );
            activity_tracker.update_progress(&progress);
            on_progress(progress)
        };
        let on_progress = &mut tracked_on_progress;

        let result = (|| -> Result<PrepareGenomeReport, String> {
            if let Some(mut manifest) = existing_manifest.clone() {
                if reindex_from_cached_files || force_refresh_from_sources {
                    // Fall through to the rebuild path below.
                } else {
                    // Checksum verification covers both source artifacts before
                    // the prepare flow knows which later checklist row will do
                    // work. Keep it phase-only rather than assigning it to a
                    // sequence or annotation step.
                    forward_prepare_progress(
                        on_progress,
                        prepare_genome_progress(
                            genome_id,
                            "verify_checksums",
                            "manifest",
                            0,
                            None,
                            None,
                        ),
                    )?;
                    let checksum_changed = ensure_manifest_checksums(&mut manifest)?;
                    let mut warnings: Vec<String> = vec![];
                    if let Some(warning) = crate::external_checksums::legacy_sha1_unverified_warning(
                        "prepared genome sequence/annotation reuse",
                    ) {
                        warnings.push(warning);
                    }
                    if let Some(warning) = cached_source_drift_warning.clone() {
                        warnings.push(warning);
                    }
                    let mut annotation_parse_report: Option<AnnotationParseReport> = None;
                    let annotation_path = Path::new(&manifest.annotation_path);
                    let wants_transcript_index = !is_genbank_annotation_path(annotation_path)
                        && !is_xml_annotation_path(annotation_path);
                    let gene_index_path = manifest
                        .gene_index_path
                        .as_ref()
                        .map(PathBuf::from)
                        .unwrap_or_else(|| install_dir.join("genes.json"));
                    let transcript_index_path = manifest
                        .transcript_index_path
                        .as_ref()
                        .map(PathBuf::from)
                        .or_else(|| {
                            wants_transcript_index.then(|| install_dir.join("transcripts.json"))
                        });
                    let sequence_bytes = fs::metadata(&manifest.sequence_path)
                        .map(|meta| meta.len())
                        .unwrap_or(0);
                    forward_prepare_progress(
                        on_progress,
                        prepare_genome_progress(
                            genome_id,
                            "reuse_sequence",
                            manifest.sequence_path.clone(),
                            sequence_bytes,
                            Some(sequence_bytes),
                            Some(100.0),
                        ),
                    )?;
                    let annotation_bytes = fs::metadata(&manifest.annotation_path)
                        .map(|meta| meta.len())
                        .unwrap_or(0);
                    forward_prepare_progress(
                        on_progress,
                        prepare_genome_progress(
                            genome_id,
                            "reuse_annotation",
                            manifest.annotation_path.clone(),
                            annotation_bytes,
                            Some(annotation_bytes),
                            Some(100.0),
                        ),
                    )?;
                    let fasta_index_bytes = fs::metadata(&manifest.fasta_index_path)
                        .map(|meta| meta.len())
                        .unwrap_or(0);
                    forward_prepare_progress(
                        on_progress,
                        prepare_genome_progress(
                            genome_id,
                            "index_fasta",
                            manifest.fasta_index_path.clone(),
                            fasta_index_bytes,
                            Some(fasta_index_bytes),
                            Some(100.0),
                        ),
                    )?;
                    if !gene_index_path.exists() {
                        let report = build_gene_index_file(
                            Path::new(&manifest.annotation_path),
                            &gene_index_path,
                            |done, total| {
                                on_progress(prepare_genome_progress(
                                    genome_id,
                                    "index_genes",
                                    canonical_or_display(Path::new(&manifest.annotation_path)),
                                    done,
                                    total,
                                    total.and_then(|t| {
                                        if t == 0 {
                                            None
                                        } else {
                                            Some((done as f64 / t as f64) * 100.0)
                                        }
                                    }),
                                ))
                            },
                        )?;
                        warnings.extend(summarize_annotation_parse_warnings(&report));
                        annotation_parse_report = Some(report);
                        manifest.gene_index_path = Some(canonical_or_display(&gene_index_path));
                        manifest.gene_index_sha256 = Some(gene_index_digest(&gene_index_path)?);
                    } else if !wants_transcript_index
                        || transcript_index_path
                            .as_ref()
                            .map(|path| path.exists())
                            .unwrap_or(false)
                    {
                        let gene_index_bytes = fs::metadata(&gene_index_path)
                            .map(|meta| meta.len())
                            .unwrap_or(0);
                        forward_prepare_progress(
                            on_progress,
                            prepare_genome_progress(
                                genome_id,
                                "reuse_gene_index",
                                canonical_or_display(&gene_index_path),
                                gene_index_bytes,
                                Some(gene_index_bytes),
                                Some(100.0),
                            ),
                        )?;
                    }
                    if wants_transcript_index
                        && let Some(transcript_index_path) = transcript_index_path.as_ref()
                        && !transcript_index_path.exists()
                    {
                        build_transcript_index_file(
                            annotation_path,
                            transcript_index_path,
                            |done, total| {
                                on_progress(prepare_genome_progress(
                                    genome_id,
                                    "index_transcripts",
                                    canonical_or_display(annotation_path),
                                    done,
                                    total,
                                    total.and_then(|t| {
                                        if t == 0 {
                                            None
                                        } else {
                                            Some((done as f64 / t as f64) * 100.0)
                                        }
                                    }),
                                ))
                            },
                        )?;
                        manifest.transcript_index_path =
                            Some(canonical_or_display(transcript_index_path));
                    }
                    let fasta_index = load_fasta_index(Path::new(&manifest.fasta_index_path))?;
                    let gene_records = load_gene_index_file(&gene_index_path)?;
                    validate_annotation_gene_contigs_against_fasta_index(
                        genome_id,
                        &fasta_index,
                        &gene_records,
                        Path::new(&manifest.sequence_path),
                        Path::new(&manifest.fasta_index_path),
                        &gene_index_path,
                    )?;
                    let blast_prefix_path = manifest
                        .blast_db_prefix
                        .as_deref()
                        .map(PathBuf::from)
                        .unwrap_or_else(|| default_blast_db_prefix(&install_dir));
                    forward_prepare_progress(
                        on_progress,
                        prepare_genome_progress(
                            genome_id,
                            "index_blast",
                            canonical_or_display(&blast_prefix_path),
                            0,
                            None,
                            None,
                        ),
                    )?;
                    let blast_outcome =
                        ensure_blast_index(Path::new(&manifest.sequence_path), &blast_prefix_path);
                    if !blast_outcome.warnings.is_empty() {
                        warnings.extend(blast_outcome.warnings.clone());
                    }
                    forward_prepare_progress(
                        on_progress,
                        prepare_genome_progress(
                            genome_id,
                            "index_blast",
                            canonical_or_display(&blast_prefix_path),
                            if blast_outcome.ready { 1 } else { 0 },
                            Some(1),
                            Some(if blast_outcome.ready { 100.0 } else { 0.0 }),
                        ),
                    )?;
                    let mut manifest_changed = checksum_changed || annotation_parse_report.is_some();
                    let gene_index_display = canonical_or_display(&gene_index_path);
                    if manifest.gene_index_path.as_deref() != Some(gene_index_display.as_str()) {
                        manifest.gene_index_path = Some(gene_index_display);
                        manifest_changed = true;
                    }
                    let transcript_index_display = transcript_index_path
                        .as_ref()
                        .map(|path| canonical_or_display(path));
                    if manifest.transcript_index_path != transcript_index_display {
                        manifest.transcript_index_path = transcript_index_display;
                        manifest_changed = true;
                    }
                    let blast_prefix = canonical_or_display(&blast_prefix_path);
                    if manifest.blast_db_prefix.as_deref() != Some(blast_prefix.as_str()) {
                        manifest.blast_db_prefix = Some(blast_prefix.clone());
                        manifest_changed = true;
                    }
                    if manifest.blast_index_executable != blast_outcome.executable {
                        manifest.blast_index_executable = blast_outcome.executable.clone();
                        manifest_changed = true;
                    }
                    if blast_outcome.ready {
                        if manifest.blast_indexed_at_unix_ms.is_none() {
                            manifest.blast_indexed_at_unix_ms = Some(now_unix_ms());
                            manifest_changed = true;
                        }
                    } else if manifest.blast_indexed_at_unix_ms.is_some() {
                        manifest.blast_indexed_at_unix_ms = None;
                        manifest_changed = true;
                    }
                    if manifest_changed {
                        Self::write_manifest(&manifest_path, &manifest)?;
                    }
                    forward_prepare_progress(
                        on_progress,
                        prepare_genome_progress(
                            genome_id,
                            "ready",
                            "manifest",
                            0,
                            None,
                            Some(100.0),
                        ),
                    )?;
                    let sequence_source_type =
                        manifest.sequence_source_type.clone().unwrap_or_else(|| {
                            classify_source_type_label(&manifest.sequence_source).to_string()
                        });
                    let annotation_source_type =
                        manifest.annotation_source_type.clone().unwrap_or_else(|| {
                            classify_source_type_label(&manifest.annotation_source).to_string()
                        });
                    let cache_summary = summarize_fasta_index(&fasta_index);
                    return Ok(PrepareGenomeReport {
                        genome_id: genome_id.to_string(),
                        lifecycle_status: "ready".to_string(),
                        reused_existing: true,
                        reused_existing_activity: false,
                        sequence_path: manifest.sequence_path,
                        annotation_path: manifest.annotation_path,
                        fasta_index_path: manifest.fasta_index_path,
                        sequence_source: Some(manifest.sequence_source.clone()),
                        annotation_source: Some(manifest.annotation_source.clone()),
                        sequence_source_type: Some(sequence_source_type),
                        annotation_source_type: Some(annotation_source_type),
                        blast_db_prefix: manifest.blast_db_prefix.clone(),
                        blast_index_ready: blast_outcome.ready,
                        blast_index_executable: blast_outcome.executable,
                        cached_contig_count: cache_summary.contig_count,
                        cached_total_span_bp: cache_summary.total_span_bp,
                        cached_longest_contig: cache_summary.longest_contig,
                        cached_longest_contig_bp: cache_summary.longest_contig_bp,
                        cached_contig_preview: cache_summary.contig_preview,
                        warnings,
                        annotation_parse_report,
                        current_activity: None,
                    });
                }
            }

            let existing_paths = if force_refresh_from_sources {
                None
            } else {
                existing_manifest.as_ref()
            };
            let manifest_sequence_source = if reindex_from_cached_files {
                existing_manifest
                    .as_ref()
                    .map(|manifest| manifest.sequence_source.clone())
                    .unwrap_or_else(|| sequence_source.clone())
            } else {
                sequence_source.clone()
            };
            let manifest_annotation_source = if reindex_from_cached_files {
                existing_manifest
                    .as_ref()
                    .map(|manifest| manifest.annotation_source.clone())
                    .unwrap_or_else(|| annotation_source.clone())
            } else {
                annotation_source.clone()
            };
            let manifest_sequence_source_type = if reindex_from_cached_files {
                existing_manifest
                    .as_ref()
                    .and_then(|manifest| manifest.sequence_source_type.clone())
                    .unwrap_or_else(|| {
                        source_type_label(sequence_resolution.source_type).to_string()
                    })
            } else {
                source_type_label(sequence_resolution.source_type).to_string()
            };
            let manifest_annotation_source_type = if reindex_from_cached_files {
                existing_manifest
                    .as_ref()
                    .and_then(|manifest| manifest.annotation_source_type.clone())
                    .unwrap_or_else(|| {
                        source_type_label(annotation_resolution.source_type).to_string()
                    })
            } else {
                source_type_label(annotation_resolution.source_type).to_string()
            };
            let sequence_path = existing_paths
                .map(|manifest| PathBuf::from(&manifest.sequence_path))
                .unwrap_or_else(|| install_dir.join("sequence.fa"));
            let annotation_ext = infer_annotation_extension(&manifest_annotation_source);
            let annotation_path = existing_paths
                .map(|manifest| PathBuf::from(&manifest.annotation_path))
                .unwrap_or_else(|| install_dir.join(format!("annotation.{annotation_ext}")));
            let fasta_index_path = existing_paths
                .map(|manifest| PathBuf::from(&manifest.fasta_index_path))
                .unwrap_or_else(|| install_dir.join("sequence.fa.fai"));
            let gene_index_path = existing_paths
                .and_then(|manifest| manifest.gene_index_path.as_ref().map(PathBuf::from))
                .unwrap_or_else(|| install_dir.join("genes.json"));
            let transcript_index_path = existing_paths
                .and_then(|manifest| manifest.transcript_index_path.as_ref().map(PathBuf::from))
                .or_else(|| {
                    (!is_genbank_annotation_path(&annotation_path)
                        && !is_xml_annotation_path(&annotation_path))
                    .then(|| install_dir.join("transcripts.json"))
                });
            let blast_prefix_path = existing_paths
                .and_then(|manifest| manifest.blast_db_prefix.as_deref().map(PathBuf::from))
                .unwrap_or_else(|| default_blast_db_prefix(&install_dir));

            if reindex_from_cached_files {
                forward_prepare_progress(
                    on_progress,
                    prepare_genome_progress(
                        genome_id,
                        "reset_indexes",
                        install_dir.display().to_string(),
                        0,
                        None,
                        Some(0.0),
                    ),
                )?;
                reset_prepared_genome_index_artifacts(
                    &fasta_index_path,
                    &gene_index_path,
                    transcript_index_path.as_deref(),
                    &blast_prefix_path,
                )?;
            }

            if reindex_from_cached_files {
                if !non_empty_regular_file_exists(&sequence_path) {
                    return Err(format!(
                        "Cannot reindex genome '{}' from cached files because prepared sequence '{}' is missing. Use source refresh/re-download instead.",
                        genome_id,
                        sequence_path.display()
                    ));
                }
                let bytes = fs::metadata(&sequence_path)
                    .map(|meta| meta.len())
                    .unwrap_or(0);
                forward_prepare_progress(
                    on_progress,
                    prepare_genome_progress(
                        genome_id,
                        "reuse_sequence",
                        canonical_or_display(&sequence_path),
                        bytes,
                        Some(bytes),
                        Some(100.0),
                    ),
                )?;
            } else if !force_refresh_from_sources && non_empty_regular_file_exists(&sequence_path) {
                let bytes = fs::metadata(&sequence_path)
                    .map(|meta| meta.len())
                    .unwrap_or(0);
                forward_prepare_progress(
                    on_progress,
                    prepare_genome_progress(
                        genome_id,
                        "reuse_sequence",
                        canonical_or_display(&sequence_path),
                        bytes,
                        Some(bytes),
                        Some(100.0),
                    ),
                )?;
            } else {
                materialize_source_with_progress(
                    &sequence_source,
                    &sequence_path,
                    |done, total| {
                        on_progress(prepare_genome_progress(
                            genome_id,
                            "download_sequence",
                            sequence_source.clone(),
                            done,
                            total,
                            total.and_then(|t| {
                                if t == 0 {
                                    None
                                } else {
                                    Some((done as f64 / t as f64) * 100.0)
                                }
                            }),
                        ))
                    },
                )?;
            }
            if reindex_from_cached_files {
                if !non_empty_regular_file_exists(&annotation_path) {
                    return Err(format!(
                        "Cannot reindex genome '{}' from cached files because prepared annotation '{}' is missing. Use source refresh/re-download instead.",
                        genome_id,
                        annotation_path.display()
                    ));
                }
                let bytes = fs::metadata(&annotation_path)
                    .map(|meta| meta.len())
                    .unwrap_or(0);
                forward_prepare_progress(
                    on_progress,
                    prepare_genome_progress(
                        genome_id,
                        "reuse_annotation",
                        canonical_or_display(&annotation_path),
                        bytes,
                        Some(bytes),
                        Some(100.0),
                    ),
                )?;
            } else if !force_refresh_from_sources && non_empty_regular_file_exists(&annotation_path)
            {
                let bytes = fs::metadata(&annotation_path)
                    .map(|meta| meta.len())
                    .unwrap_or(0);
                forward_prepare_progress(
                    on_progress,
                    prepare_genome_progress(
                        genome_id,
                        "reuse_annotation",
                        canonical_or_display(&annotation_path),
                        bytes,
                        Some(bytes),
                        Some(100.0),
                    ),
                )?;
            } else {
                materialize_source_with_progress(
                    &annotation_source,
                    &annotation_path,
                    |done, total| {
                        on_progress(prepare_genome_progress(
                            genome_id,
                            "download_annotation",
                            annotation_source.clone(),
                            done,
                            total,
                            total.and_then(|t| {
                                if t == 0 {
                                    None
                                } else {
                                    Some((done as f64 / t as f64) * 100.0)
                                }
                            }),
                        ))
                    },
                )?;
            }
            build_fasta_index_with_progress(&sequence_path, &fasta_index_path, |done, total| {
                on_progress(prepare_genome_progress(
                    genome_id,
                    "index_fasta",
                    canonical_or_display(&sequence_path),
                    done,
                    total,
                    total.and_then(|t| {
                        if t == 0 {
                            None
                        } else {
                            Some((done as f64 / t as f64) * 100.0)
                        }
                    }),
                ))
            })?;
            let wants_transcript_index = !is_genbank_annotation_path(&annotation_path)
                && !is_xml_annotation_path(&annotation_path);
            let reuse_gene_index = !reindex_from_cached_files
                && !force_refresh_from_sources
                && non_empty_regular_file_exists(&gene_index_path);
            let annotation_parse_report = if reuse_gene_index {
                let bytes = fs::metadata(&gene_index_path)
                    .map(|meta| meta.len())
                    .unwrap_or(0);
                forward_prepare_progress(
                    on_progress,
                    prepare_genome_progress(
                        genome_id,
                        "reuse_gene_index",
                        canonical_or_display(&gene_index_path),
                        bytes,
                        Some(bytes),
                        Some(100.0),
                    ),
                )?;
                None
            } else {
                Some(build_gene_index_file(
                    &annotation_path,
                    &gene_index_path,
                    |done, total| {
                        on_progress(prepare_genome_progress(
                            genome_id,
                            "index_genes",
                            canonical_or_display(&annotation_path),
                            done,
                            total,
                            total.and_then(|t| {
                                if t == 0 {
                                    None
                                } else {
                                    Some((done as f64 / t as f64) * 100.0)
                                }
                            }),
                        ))
                    },
                )?)
            };
            if wants_transcript_index
                && let Some(transcript_index_path) = transcript_index_path.as_ref()
            {
                if reuse_gene_index && non_empty_regular_file_exists(transcript_index_path) {
                    let bytes = fs::metadata(transcript_index_path)
                        .map(|meta| meta.len())
                        .unwrap_or(0);
                    forward_prepare_progress(
                        on_progress,
                        prepare_genome_progress(
                            genome_id,
                            "reuse_transcript_index",
                            canonical_or_display(transcript_index_path),
                            bytes,
                            Some(bytes),
                            Some(100.0),
                        ),
                    )?;
                } else {
                    build_transcript_index_file(
                        &annotation_path,
                        transcript_index_path,
                        |done, total| {
                            on_progress(prepare_genome_progress(
                                genome_id,
                                "index_transcripts",
                                canonical_or_display(&annotation_path),
                                done,
                                total,
                                total.and_then(|t| {
                                    if t == 0 {
                                        None
                                    } else {
                                        Some((done as f64 / t as f64) * 100.0)
                                    }
                                }),
                            ))
                        },
                    )?;
                }
            }
            let fasta_index = load_fasta_index(&fasta_index_path)?;
            let gene_records = load_gene_index_file(&gene_index_path)?;
            validate_annotation_gene_contigs_against_fasta_index(
                genome_id,
                &fasta_index,
                &gene_records,
                &sequence_path,
                &fasta_index_path,
                &gene_index_path,
            )?;
            forward_prepare_progress(
                on_progress,
                prepare_genome_progress(
                    genome_id,
                    "index_blast",
                    canonical_or_display(&blast_prefix_path),
                    0,
                    None,
                    None,
                ),
            )?;
            let blast_outcome = ensure_blast_index(&sequence_path, &blast_prefix_path);
            forward_prepare_progress(
                on_progress,
                prepare_genome_progress(
                    genome_id,
                    "index_blast",
                    canonical_or_display(&blast_prefix_path),
                    if blast_outcome.ready { 1 } else { 0 },
                    Some(1),
                    Some(if blast_outcome.ready { 100.0 } else { 0.0 }),
                ),
            )?;

            let manifest = GenomeInstallManifest {
                genome_id: genome_id.to_string(),
                sequence_source: manifest_sequence_source,
                annotation_source: manifest_annotation_source,
                sequence_source_type: Some(manifest_sequence_source_type),
                annotation_source_type: Some(manifest_annotation_source_type),
                sequence_sha1: compute_file_sha1(&sequence_path)?,
                annotation_sha1: compute_file_sha1(&annotation_path)?,
                sequence_path: canonical_or_display(&sequence_path),
                annotation_path: canonical_or_display(&annotation_path),
                fasta_index_path: canonical_or_display(&fasta_index_path),
                gene_index_path: Some(canonical_or_display(&gene_index_path)),
                // A loose index can predate the materialized annotation. Do not bless it.
                gene_index_sha256: if reuse_gene_index {
                    None
                } else {
                    Some(gene_index_digest(&gene_index_path)?)
                },
                transcript_index_path: transcript_index_path
                    .as_ref()
                    .map(|path| canonical_or_display(path)),
                blast_db_prefix: Some(canonical_or_display(&blast_prefix_path)),
                blast_index_executable: blast_outcome.executable.clone(),
                blast_indexed_at_unix_ms: blast_outcome.ready.then_some(now_unix_ms()),
                blast_index_kind: BlastDatabaseIndexKind::GenomicDna,
                blast_masking: Some("source_fasta_as_prepared".to_string()),
                installed_at_unix_ms: now_unix_ms(),
            };
            Self::write_manifest(&manifest_path, &manifest)?;

            forward_prepare_progress(
                on_progress,
                prepare_genome_progress(genome_id, "ready", "manifest", 0, None, Some(100.0)),
            )?;

            let mut warnings = blast_outcome.warnings;
            if let Some(warning) = crate::external_checksums::legacy_sha1_unverified_warning(
                "prepared genome sequence/annotation manifest",
            ) {
                warnings.push(warning);
            }
            if let Some(warning) = cached_source_drift_warning {
                warnings.push(warning);
            }
            if let Some(report) = annotation_parse_report.as_ref() {
                warnings.extend(summarize_annotation_parse_warnings(report));
            }
            let cache_summary = summarize_fasta_index(&fasta_index);

            Ok(PrepareGenomeReport {
                genome_id: genome_id.to_string(),
                lifecycle_status: "ready".to_string(),
                reused_existing: reindex_from_cached_files,
                reused_existing_activity: false,
                sequence_path: manifest.sequence_path,
                annotation_path: manifest.annotation_path,
                fasta_index_path: manifest.fasta_index_path,
                sequence_source: Some(manifest.sequence_source.clone()),
                annotation_source: Some(manifest.annotation_source.clone()),
                sequence_source_type: manifest.sequence_source_type.clone(),
                annotation_source_type: manifest.annotation_source_type.clone(),
                blast_db_prefix: manifest.blast_db_prefix.clone(),
                blast_index_ready: blast_outcome.ready,
                blast_index_executable: blast_outcome.executable,
                cached_contig_count: cache_summary.contig_count,
                cached_total_span_bp: cache_summary.total_span_bp,
                cached_longest_contig: cache_summary.longest_contig,
                cached_longest_contig_bp: cache_summary.longest_contig_bp,
                cached_contig_preview: cache_summary.contig_preview,
                warnings,
                annotation_parse_report,
                current_activity: None,
            })
        })();

        match &result {
            Ok(_) => activity_tracker.finish_success(),
            Err(error) => {
                if is_prepare_cancelled_error(error) {
                    runtime_frame.cancel(error);
                } else {
                    runtime_frame.fail(error);
                }
                activity_tracker.finish_failure(error);
            }
        }
        result
    }

    /// Extract a 1-based inclusive genomic interval from prepared sequence.
    pub fn get_sequence_region(
        &self,
        genome_id: &str,
        chromosome: &str,
        start_1based: usize,
        end_1based: usize,
    ) -> Result<String, String> {
        self.get_sequence_region_with_cache(genome_id, chromosome, start_1based, end_1based, None)
    }

    /// Extract a 1-based inclusive genomic interval with explicit cache
    /// override.
    ///
    /// Chromosome aliases with/without `chr` prefix are tried automatically.
    pub fn get_sequence_region_with_cache(
        &self,
        genome_id: &str,
        chromosome: &str,
        start_1based: usize,
        end_1based: usize,
        cache_dir_override: Option<&str>,
    ) -> Result<String, String> {
        self.read_prepared_sequence_region(
            genome_id,
            chromosome,
            start_1based,
            end_1based,
            cache_dir_override,
            true,
            None,
        )
    }

    /// Read only this prepared catalog entry; never select a compatible assembly.
    pub(crate) fn get_exact_sequence_region_with_cache(
        &self,
        genome_id: &str,
        chromosome: &str,
        start_1based: usize,
        end_1based: usize,
        cache_dir_override: Option<&str>,
    ) -> Result<String, String> {
        self.read_prepared_sequence_region(
            genome_id,
            chromosome,
            start_1based,
            end_1based,
            cache_dir_override,
            false,
            None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn read_prepared_sequence_region(
        &self,
        genome_id: &str,
        chromosome: &str,
        start_1based: usize,
        end_1based: usize,
        cache_dir_override: Option<&str>,
        allow_compatible: bool,
        index_cache: Option<&mut prepared_sequence_reader::SequenceIndexCache>,
    ) -> Result<String, String> {
        if start_1based == 0 {
            return Err("Coordinates must be 1-based (start >= 1)".to_string());
        }
        if end_1based < start_1based {
            return Err(format!(
                "Invalid interval: start ({start_1based}) is greater than end ({end_1based})"
            ));
        }
        let resolved_genome_id = if allow_compatible {
            self.resolve_prepared_genome_id(genome_id, cache_dir_override)?
                .resolved_genome_id
        } else {
            self.resolve_entry_key(genome_id)?
        };
        let entry = self.entry(&resolved_genome_id)?;
        let manifest_path = self
            .install_dir(&resolved_genome_id, entry, cache_dir_override)
            .join("manifest.json");

        let manifest = Self::load_manifest(&manifest_path)?;
        Self::validate_manifest_files(&manifest)?;

        let uncached_index;
        let index = if let Some(cache) = index_cache {
            cache.bind_manifest(&manifest_path, &manifest)?;
            cache.index(Path::new(&manifest.fasta_index_path))?
        } else {
            uncached_index = load_fasta_index(Path::new(&manifest.fasta_index_path))?;
            &uncached_index
        };
        let chr_candidates = chromosome_lookup_candidates(chromosome);

        let index_entry = chr_candidates
            .iter()
            .find_map(|name| index.get(name))
            .ok_or_else(|| {
                let mut tried_aliases = chr_candidates.clone();
                tried_aliases.sort_unstable();
                tried_aliases.dedup();

                let mut available: Vec<String> = index.keys().cloned().collect();
                available.sort_unstable();
                let query_lower = chromosome.trim().to_ascii_lowercase();
                let query_normalized = normalize_chromosome_token(chromosome);
                let mut suggestions = available
                    .iter()
                    .filter_map(|candidate| {
                        let candidate_lower = candidate.to_ascii_lowercase();
                        let candidate_normalized = normalize_chromosome_token(candidate);
                        let query_numeric = !query_normalized.is_empty()
                            && query_normalized.chars().all(|ch| ch.is_ascii_digit());
                        let candidate_numeric = !candidate_normalized.is_empty()
                            && candidate_normalized.chars().all(|ch| ch.is_ascii_digit());
                        let allow_shorter_partial = !(query_numeric && candidate_numeric);
                        let score = if candidate_normalized == query_normalized {
                            0u8
                        } else if !query_normalized.is_empty()
                            && (candidate_normalized.starts_with(&query_normalized)
                                || (allow_shorter_partial
                                    && query_normalized.starts_with(&candidate_normalized)))
                        {
                            1u8
                        } else if !query_lower.is_empty()
                            && (candidate_lower.contains(&query_lower)
                                || (allow_shorter_partial
                                    && query_lower.contains(&candidate_lower)))
                        {
                            2u8
                        } else {
                            return None;
                        };
                        Some((score, candidate.clone()))
                    })
                    .collect::<Vec<_>>();
                suggestions.sort_by(|left, right| {
                    left.0
                        .cmp(&right.0)
                        .then(left.1.len().cmp(&right.1.len()))
                        .then(left.1.cmp(&right.1))
                });
                let mut suggested_names = Vec::new();
                for (_, name) in suggestions {
                    if suggested_names.iter().any(|v| v == &name) {
                        continue;
                    }
                    suggested_names.push(name);
                    if suggested_names.len() >= 8 {
                        break;
                    }
                }
                let preview_limit = 12usize;
                let preview_items = available
                    .iter()
                    .take(preview_limit)
                    .cloned()
                    .collect::<Vec<_>>();
                let mut preview = preview_items.join(", ");
                let hidden = available.len().saturating_sub(preview_items.len());
                if hidden > 0 {
                    preview.push_str(&format!(", ... (+{hidden} more)"));
                }
                if preview.is_empty() {
                    preview = "(none)".to_string();
                }
                let case_hint = available
                    .iter()
                    .find(|name| name.eq_ignore_ascii_case(chromosome))
                    .map(|name| format!(" Case-sensitive match exists as '{name}'."))
                    .unwrap_or_default();
                let suggestions_hint = if suggested_names.is_empty() {
                    String::new()
                } else {
                    format!(
                        " Suggested matching contigs: {}.",
                        suggested_names.join(", ")
                    )
                };
                format!(
                    "Chromosome/contig '{}' not found in genome '{}'. Tried aliases: {}. \
Available contigs ({}): {}. This can happen when prepared sequence/annotation naming differs \
or cache contents are stale; re-run PrepareGenome for this genome/cache. Prepared sequence='{}'; \
FASTA index='{}'.{}{}",
                    chromosome,
                    resolved_genome_id,
                    tried_aliases.join(", "),
                    available.len(),
                    preview,
                    manifest.sequence_path,
                    manifest.fasta_index_path,
                    case_hint,
                    suggestions_hint
                )
            })?;

        let end_u64 = end_1based as u64;
        if end_u64 > index_entry.length {
            return Err(format!(
                "Requested end {} exceeds chromosome length {}",
                end_1based, index_entry.length
            ));
        }

        read_fasta_slice(
            Path::new(&manifest.sequence_path),
            index_entry,
            start_1based as u64,
            end_1based as u64,
        )
    }

    /// List prepared chromosome/contig lengths, sorted by descending size.
    ///
    /// Values are read from the prepared FASTA index rather than by rescanning
    /// the sequence file linearly.
    pub fn list_chromosome_lengths(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<Vec<GenomeChromosomeRecord>, String> {
        let prepared = self.resolve_prepared_genome_id(genome_id, cache_dir_override)?;
        let resolved_genome_id = prepared.resolved_genome_id;
        let entry = self.entry(&resolved_genome_id)?;
        let manifest_path = self
            .install_dir(&resolved_genome_id, entry, cache_dir_override)
            .join("manifest.json");
        let manifest = Self::load_manifest(&manifest_path)?;
        Self::validate_manifest_files(&manifest)?;
        let index = load_fasta_index(Path::new(&manifest.fasta_index_path))?;
        let mut chromosomes = index
            .into_iter()
            .map(|(chromosome, entry)| {
                let length_bp = usize::try_from(entry.length).map_err(|_| {
                    format!(
                        "Chromosome/contig '{}' length exceeds supported platform range",
                        chromosome
                    )
                })?;
                Ok(GenomeChromosomeRecord {
                    chromosome,
                    length_bp,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        chromosomes.sort_by(|a, b| {
            b.length_bp
                .cmp(&a.length_bp)
                .then(a.chromosome.cmp(&b.chromosome))
        });
        Ok(chromosomes)
    }

    /// Load the exact local index for gene-set comparison, without lazy repair.
    pub(crate) fn gene_set_index(
        &self,
        requested: &str,
        cache: Option<&str>,
    ) -> Result<GeneSetIndex, String> {
        let prepared = self.resolve_prepared_genome_id(requested, cache)?;
        let id = prepared.resolved_genome_id;
        let entry = self.entry(&id)?;
        let dir = self.install_dir(&id, entry, cache);
        let manifest = Self::load_manifest(&dir.join("manifest.json"))?;
        Self::validate_manifest_files(&manifest)?;
        if manifest.genome_id != id {
            return Err(format!("Manifest genome '{}' does not match '{id}'", manifest.genome_id));
        }
        for (kind, local, remote, installed) in [
            ("sequence", &entry.sequence_local, &entry.sequence_remote, &manifest.sequence_source),
            ("annotation", &entry.annotations_local, &entry.annotations_remote, &manifest.annotation_source),
        ] {
            // Catalog source resolution here is string/path handling, not acquisition.
            if let Ok(source) = self.resolve_source_with_type(&id, kind, local.as_ref(), remote.as_ref(), entry)
                && !sources_equivalent(installed, &source.source)
            {
                return Err(format!("Installed {kind} source conflicts with the catalog for '{id}'"));
            }
        }
        let path = manifest.gene_index_path.as_ref().map(PathBuf::from)
            .unwrap_or_else(|| dir.join("genes.json"));
        let bytes = fs::read(&path).map_err(|e| format!("Cannot read prepared gene index '{}': {e}", path.display()))?;
        let digest = crate::digest_utils::sha256_prefixed_bytes(&bytes);
        if manifest.gene_index_sha256.as_ref().is_some_and(|expected| expected != &digest) {
            return Err(format!("Gene index SHA-256 disagrees with the build manifest for '{id}'"));
        }
        let genes: Vec<GenomeGeneRecord> = serde_json::from_slice(&bytes)
            .map_err(|e| format!("Invalid gene index '{}': {e}", path.display()))?;
        if genes.is_empty() {
            return Err(format!("Empty prepared gene index for '{id}'"));
        }
        let clean = |s: &str| (!s.trim().is_empty()).then(|| s.trim().to_owned());
        let template_release = entry.annotations_remote.as_deref()
            .filter(|url| sources_equivalent(url, &manifest.annotation_source))
            .and_then(|_| ensembl_template_metadata(entry))
            .map(|template| template.release.to_string());
        let declared_release = entry.annotation_release.as_deref().and_then(clean);
        if let (Some(a), Some(b)) = (&declared_release, &template_release)
            && a != b
        {
            return Err(format!("Conflicting annotation releases for '{id}'"));
        }
        Ok(GeneSetIndex {
            genes,
            fallback_warning: prepared.fallback_warning,
            context: gentle_protocol::BiologicalContext {
                genome_id: Some(id.clone()),
                organism: entry.species.as_deref().and_then(clean),
                taxon_id: entry.ncbi_taxonomy_id.map(|n| n.to_string()),
                assembly_accession: entry.ncbi_assembly_accession.as_deref().and_then(clean),
                annotation_source: clean(&manifest.annotation_source),
                annotation_release: declared_release.or(template_release),
                ..Default::default()
            },
            evidence: gentle_protocol::gene_sets::GeneSetIndexEvidence {
                requested_genome_id: requested.to_owned(),
                genome_id: id,
                gene_index_sha256: digest,
                build_gene_index_sha256: manifest.gene_index_sha256,
                sequence_sha1: manifest.sequence_sha1,
                annotation_sha1: manifest.annotation_sha1,
            },
        })
    }

    /// List gene-like annotation records from the prepared gene index.
    ///
    /// If the index is missing but manifest files are valid, it is rebuilt from
    /// the prepared annotation source.
    pub fn list_gene_regions(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<Vec<GenomeGeneRecord>, String> {
        let prepared = self.resolve_prepared_genome_id(genome_id, cache_dir_override)?;
        let resolved_genome_id = prepared.resolved_genome_id;
        let entry = self.entry(&resolved_genome_id)?;
        let install_dir = self.install_dir(&resolved_genome_id, entry, cache_dir_override);
        let manifest_path = install_dir.join("manifest.json");

        let mut manifest = Self::load_manifest(&manifest_path)?;
        Self::validate_manifest_files(&manifest)?;
        let gene_index_path = manifest
            .gene_index_path
            .as_ref()
            .map(PathBuf::from)
            .unwrap_or_else(|| install_dir.join("genes.json"));
        if !gene_index_path.exists() {
            let _ = build_gene_index_file(
                Path::new(&manifest.annotation_path),
                &gene_index_path,
                |_done, _total| true,
            )?;
            manifest.gene_index_path = Some(canonical_or_display(&gene_index_path));
            manifest.gene_index_sha256 = Some(gene_index_digest(&gene_index_path)?);
            Self::write_manifest(&manifest_path, &manifest)?;
        }
        load_gene_index_file(&gene_index_path)
    }

    /// List transcript/exon records overlapping one extracted gene interval.
    ///
    /// This is used to project annotation-backed transcript structures into
    /// extracted gene slices (for example for isoform architecture views).
    /// Non-tabular sources (GenBank/XML) return an explicit unsupported-index
    /// error. Optional annotation consumers may retain it as a warning, never
    /// interpret it as evidence that the locus has no transcripts.
    pub fn list_gene_transcript_records(
        &self,
        genome_id: &str,
        chromosome: &str,
        start_1based: usize,
        end_1based: usize,
        gene_id_hint: Option<&str>,
        gene_name_hint: Option<&str>,
        cache_dir_override: Option<&str>,
    ) -> Result<Vec<GenomeTranscriptRecord>, String> {
        if start_1based == 0 || end_1based < start_1based {
            return Err(format!(
                "Invalid gene interval {}:{}-{}",
                chromosome, start_1based, end_1based
            ));
        }

        let prepared = self.resolve_prepared_genome_id(genome_id, cache_dir_override)?;
        let resolved_genome_id = prepared.resolved_genome_id;
        let entry = self.entry(&resolved_genome_id)?;
        let install_dir = self.install_dir(&resolved_genome_id, entry, cache_dir_override);
        let manifest_path = install_dir.join("manifest.json");

        let mut manifest = Self::load_manifest(&manifest_path)?;
        Self::validate_manifest_files(&manifest)?;
        let annotation_path = PathBuf::from(&manifest.annotation_path);
        if !annotation_path.exists() {
            return Err(format!(
                "Prepared annotation file '{}' is missing",
                annotation_path.display()
            ));
        }
        validate_transcript_index_annotation_format(&resolved_genome_id, &annotation_path)
            .map_err(|error| error.to_string())?;
        let transcript_index_path = manifest
            .transcript_index_path
            .as_ref()
            .map(PathBuf::from)
            .unwrap_or_else(|| install_dir.join("transcripts.json"));
        let all_transcripts = if transcript_index_path.exists() {
            load_transcript_index_file_cached(&transcript_index_path)?
        } else {
            match build_transcript_index_file(&annotation_path, &transcript_index_path, |_, _| true)
            {
                Ok(()) => {
                    manifest.transcript_index_path =
                        Some(canonical_or_display(&transcript_index_path));
                    let _ = Self::write_manifest(&manifest_path, &manifest);
                    load_transcript_index_file_cached(&transcript_index_path)?
                }
                Err(_) => Arc::new(parse_tabular_annotation_transcript_records_with_progress(
                    &annotation_path,
                    |_, _| true,
                )?),
            }
        };

        Ok(filter_transcript_records_for_interval(
            all_transcripts.as_ref(),
            chromosome,
            start_1based,
            end_1based,
            gene_id_hint,
            gene_name_hint,
        ))
    }

    /// Load every transcript record from one validated prepared genome.
    ///
    /// The returned `Arc` shares the process-wide transcript-index cache so
    /// promoterome-style analyses can scan the annotation once without cloning
    /// hundreds of thousands of records or reparsing the GTF.
    /// GenBank/XML sources return `Unsupported`, including when an old sidecar
    /// exists. Other load failures are explicit unavailable-index errors; only
    /// a successfully loaded tabular index can return an empty record set.
    pub fn list_all_transcript_records(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<Arc<Vec<GenomeTranscriptRecord>>, EngineError> {
        let unavailable = |detail: String| {
            EngineError::invalid_input(format!(
                "Prepared transcript index unavailable for genome '{genome_id}': {detail}"
            ))
        };
        let prepared = self
            .resolve_prepared_genome_id(genome_id, cache_dir_override)
            .map_err(&unavailable)?;
        let resolved_genome_id = prepared.resolved_genome_id;
        let entry = self.entry(&resolved_genome_id).map_err(&unavailable)?;
        let install_dir = self.install_dir(&resolved_genome_id, entry, cache_dir_override);
        let manifest_path = install_dir.join("manifest.json");
        let mut manifest = Self::load_manifest(&manifest_path).map_err(&unavailable)?;
        Self::validate_manifest_files(&manifest).map_err(&unavailable)?;
        let annotation_path = PathBuf::from(&manifest.annotation_path);
        validate_transcript_index_annotation_format(&resolved_genome_id, &annotation_path)?;
        let transcript_index_path = manifest
            .transcript_index_path
            .as_ref()
            .map(PathBuf::from)
            .unwrap_or_else(|| install_dir.join("transcripts.json"));
        if !transcript_index_path.exists() {
            build_transcript_index_file(&annotation_path, &transcript_index_path, |_, _| true)
                .map_err(&unavailable)?;
            manifest.transcript_index_path = Some(canonical_or_display(&transcript_index_path));
            Self::write_manifest(&manifest_path, &manifest).map_err(&unavailable)?;
        }
        load_transcript_index_file_cached(&transcript_index_path).map_err(unavailable)
    }

    /// Run BLASTN of query sequence against the prepared genome index.
    ///
    /// The returned report preserves command/stderr/warning context so callers
    /// can debug missing binaries, stale indexes, or unexpected tool output.
    pub fn blast_sequence(
        &self,
        genome_id: &str,
        query_sequence: &str,
        max_hits: usize,
        task: Option<&str>,
    ) -> Result<GenomeBlastReport, String> {
        self.blast_sequence_with_cache(genome_id, query_sequence, max_hits, task, None)
    }

    /// Run BLASTN with an explicit cache-root override.
    pub fn blast_sequence_with_cache(
        &self,
        genome_id: &str,
        query_sequence: &str,
        max_hits: usize,
        task: Option<&str>,
        cache_dir_override: Option<&str>,
    ) -> Result<GenomeBlastReport, String> {
        let mut never_cancel = || false;
        self.blast_sequence_with_cache_and_cancel(
            genome_id,
            query_sequence,
            max_hits,
            task,
            cache_dir_override,
            &mut never_cancel,
        )
    }

    /// Run BLASTN with an explicit cache-root override and cooperative
    /// cancellation callback.
    pub fn blast_sequence_with_cache_and_cancel(
        &self,
        genome_id: &str,
        query_sequence: &str,
        max_hits: usize,
        task: Option<&str>,
        cache_dir_override: Option<&str>,
        should_cancel: &mut dyn FnMut() -> bool,
    ) -> Result<GenomeBlastReport, String> {
        self.blast_sequence_with_cache_and_cancel_mode(
            genome_id,
            query_sequence,
            max_hits,
            task,
            cache_dir_override,
            true,
            false,
            should_cancel,
        )
    }

    /// Run an exhaustive short-query BLAST with a subject limit proven to
    /// exceed the validated database sequence count.
    ///
    /// `hit_warning_threshold` is retained in provenance and may trigger a
    /// warning. It is not used as the BLAST subject limit.
    pub fn blast_sequence_complete_with_cache(
        &self,
        genome_id: &str,
        query_sequence: &str,
        hit_warning_threshold: usize,
        task: Option<&str>,
        cache_dir_override: Option<&str>,
    ) -> Result<GenomeBlastReport, String> {
        let mut never_cancel = || false;
        self.blast_sequence_with_cache_and_cancel_mode(
            genome_id,
            query_sequence,
            hit_warning_threshold,
            task,
            cache_dir_override,
            false,
            false,
            &mut never_cancel,
        )
    }

    /// Run an exhaustive BLAST search and retain aligned query/subject strings.
    ///
    /// This is intended for query-coordinate projections. Existing summary and
    /// primer-specificity callers keep the legacy 13-field command contract.
    pub fn blast_sequence_complete_aligned_with_cache(
        &self,
        genome_id: &str,
        query_sequence: &str,
        hit_warning_threshold: usize,
        task: Option<&str>,
        cache_dir_override: Option<&str>,
    ) -> Result<GenomeBlastReport, String> {
        let mut never_cancel = || false;
        self.blast_sequence_complete_aligned_with_cache_and_cancel(
            genome_id,
            query_sequence,
            hit_warning_threshold,
            task,
            cache_dir_override,
            &mut never_cancel,
        )
    }

    /// Complete aligned search with cooperative cancellation while BLAST runs.
    pub fn blast_sequence_complete_aligned_with_cache_and_cancel(
        &self,
        genome_id: &str,
        query_sequence: &str,
        hit_warning_threshold: usize,
        task: Option<&str>,
        cache_dir_override: Option<&str>,
        should_cancel: &mut dyn FnMut() -> bool,
    ) -> Result<GenomeBlastReport, String> {
        self.blast_sequence_with_cache_and_cancel_mode(
            genome_id,
            query_sequence,
            hit_warning_threshold,
            task,
            cache_dir_override,
            false,
            true,
            should_cancel,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn blast_sequence_with_cache_and_cancel_mode(
        &self,
        genome_id: &str,
        query_sequence: &str,
        max_hits: usize,
        task: Option<&str>,
        cache_dir_override: Option<&str>,
        limit_subjects: bool,
        include_alignment_strings: bool,
        should_cancel: &mut dyn FnMut() -> bool,
    ) -> Result<GenomeBlastReport, String> {
        if should_cancel() {
            return Err(blast_cancelled_error("before blast start"));
        }
        if max_hits == 0 {
            return Err("BLAST search requires max_hits >= 1".to_string());
        }
        let task = normalize_blast_task(task)?;
        let query = normalize_blast_query_sequence(query_sequence)?;

        let requested_entry_id = self.resolve_entry_key(genome_id)?;
        let prepared =
            if self.has_blast_sequence_resource_ready(&requested_entry_id, cache_dir_override)? {
                PreparedGenomeResolution {
                    requested_genome_id: genome_id.to_string(),
                    resolved_genome_id: requested_entry_id,
                    fallback_warning: None,
                }
            } else {
                self.resolve_prepared_genome_id(genome_id, cache_dir_override)?
            };
        let resolved_genome_id = prepared.resolved_genome_id;
        let mut additional_warnings: Vec<String> = vec![];
        if let Some(warning) = prepared.fallback_warning {
            additional_warnings.push(warning);
        }
        let entry = self.entry(&resolved_genome_id)?;
        let install_dir = self.install_dir(&resolved_genome_id, entry, cache_dir_override);
        let resource_manifest_path = install_dir.join(BLAST_SEQUENCE_RESOURCE_MANIFEST_FILE);
        let (blast_prefix_path, mut blast_outcome) = if resource_manifest_path.exists() {
            let mut manifest =
                Self::load_blast_sequence_resource_manifest(&resource_manifest_path)?;
            Self::validate_blast_sequence_resource_manifest(&manifest)?;
            let blast_prefix_path = PathBuf::from(&manifest.blast_db_prefix);
            let blast_outcome =
                ensure_blast_index(Path::new(&manifest.sequence_path), &blast_prefix_path);
            let mut manifest_changed = false;
            if manifest.blast_index_executable != blast_outcome.executable {
                manifest.blast_index_executable = blast_outcome.executable.clone();
                manifest_changed = true;
            }
            if blast_outcome.ready {
                if manifest.blast_indexed_at_unix_ms.is_none() {
                    manifest.blast_indexed_at_unix_ms = Some(now_unix_ms());
                    manifest_changed = true;
                }
            } else if manifest.blast_indexed_at_unix_ms.is_some() {
                manifest.blast_indexed_at_unix_ms = None;
                manifest_changed = true;
            }
            if manifest_changed {
                Self::write_blast_sequence_resource_manifest(&resource_manifest_path, &manifest)?;
            }
            (blast_prefix_path, blast_outcome)
        } else {
            let manifest_path = install_dir.join("manifest.json");
            let mut manifest = Self::load_manifest(&manifest_path)?;
            Self::validate_manifest_files(&manifest)?;
            let blast_prefix_path = manifest
                .blast_db_prefix
                .as_deref()
                .map(PathBuf::from)
                .unwrap_or_else(|| default_blast_db_prefix(&install_dir));
            let blast_outcome =
                ensure_blast_index(Path::new(&manifest.sequence_path), &blast_prefix_path);
            let mut manifest_changed = false;
            let blast_prefix = canonical_or_display(&blast_prefix_path);
            if manifest.blast_db_prefix.as_deref() != Some(blast_prefix.as_str()) {
                manifest.blast_db_prefix = Some(blast_prefix);
                manifest_changed = true;
            }
            if manifest.blast_index_executable != blast_outcome.executable {
                manifest.blast_index_executable = blast_outcome.executable.clone();
                manifest_changed = true;
            }
            if blast_outcome.ready {
                if manifest.blast_indexed_at_unix_ms.is_none() {
                    manifest.blast_indexed_at_unix_ms = Some(now_unix_ms());
                    manifest_changed = true;
                }
            } else if manifest.blast_indexed_at_unix_ms.is_some() {
                manifest.blast_indexed_at_unix_ms = None;
                manifest_changed = true;
            }
            if manifest_changed {
                Self::write_manifest(&manifest_path, &manifest)?;
            }
            (blast_prefix_path, blast_outcome)
        };
        let blast_prefix = canonical_or_display(&blast_prefix_path);
        if !blast_outcome.ready {
            let detail = if blast_outcome.warnings.is_empty() {
                "no index files found and makeblastdb could not build one".to_string()
            } else {
                blast_outcome.warnings.join(" | ")
            };
            return Err(format!(
                "BLAST index for genome '{}' is not ready (db='{}'): {}",
                resolved_genome_id, blast_prefix, detail
            ));
        }
        if should_cancel() {
            return Err(blast_cancelled_error("before blast launch"));
        }
        let exhaustive_subject_limit = if limit_subjects {
            None
        } else {
            let inspection = self
                .inspect_blast_database(&resolved_genome_id, cache_dir_override)?
                .ok_or_else(|| {
                    format!(
                        "Could not prove exhaustive BLAST coverage for '{}': no database inspection is available",
                        resolved_genome_id
                    )
                })?;
            if inspection.validation_status != "valid" {
                return Err(format!(
                    "Could not prove exhaustive BLAST coverage for '{}': database validation status is '{}'",
                    resolved_genome_id, inspection.validation_status
                ));
            }
            let sequence_count = inspection.sequence_count.filter(|count| *count > 0).ok_or_else(
                || {
                    format!(
                        "Could not prove exhaustive BLAST coverage for '{}': database sequence count is unavailable",
                        resolved_genome_id
                    )
                },
            )?;
            Some(sequence_count.checked_add(1).ok_or_else(|| {
                format!(
                    "Could not derive a safe exhaustive BLAST subject limit for '{}'",
                    resolved_genome_id
                )
            })?)
        };

        let blastn_executable = resolve_tool_executable(BLASTN_ENV_BIN, DEFAULT_BLASTN_BIN);
        let mut query_file = NamedTempFile::new_in(&install_dir).map_err(|e| {
            format!(
                "Could not create temporary BLAST query file in '{}': {e}",
                install_dir.display()
            )
        })?;
        write!(query_file, ">query\n{}\n", query)
            .map_err(|e| format!("Could not write temporary BLAST query file: {e}"))?;
        query_file
            .flush()
            .map_err(|e| format!("Could not flush temporary BLAST query file: {e}"))?;
        let query_path = canonical_or_display(query_file.path());

        let mut args = vec![
            "-db".to_string(),
            blast_prefix.clone(),
            "-query".to_string(),
            query_path,
            "-task".to_string(),
            task.clone(),
            "-outfmt".to_string(),
            if include_alignment_strings {
                BLASTN_ALIGNED_OUTFMT_FIELDS.to_string()
            } else {
                BLASTN_OUTFMT_FIELDS.to_string()
            },
        ];
        if limit_subjects {
            args.extend(["-max_target_seqs".to_string(), max_hits.to_string()]);
        } else {
            args.extend([
                "-evalue".to_string(),
                "1000".to_string(),
                "-dust".to_string(),
                "no".to_string(),
                "-soft_masking".to_string(),
                "false".to_string(),
                "-max_target_seqs".to_string(),
                exhaustive_subject_limit
                    .ok_or_else(|| {
                        "Internal error: complete BLAST search has no subject limit".to_string()
                    })?
                    .to_string(),
            ]);
        }
        let mut child = Command::new(&blastn_executable)
            .args(&args)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|e| {
                if e.kind() == std::io::ErrorKind::NotFound {
                    format!(
                        "Could not find blastn executable '{}'. Install BLAST+ or set {}",
                        blastn_executable, BLASTN_ENV_BIN
                    )
                } else {
                    format!(
                        "Could not run blastn executable '{}' with args [{}]: {}",
                        blastn_executable,
                        args.join(" "),
                        e
                    )
                }
            })?;
        let output = wait_for_child_output_with_cancel(
            &mut child,
            &blastn_executable,
            &args,
            should_cancel,
        )?;
        let stdout = String::from_utf8_lossy(&output.stdout).to_string();
        let stderr = String::from_utf8_lossy(&output.stderr).to_string();
        if !output.status.success() {
            return Err(format!(
                "blastn search failed: {} {} (status={:?}, stderr='{}')",
                blastn_executable,
                args.join(" "),
                output.status.code(),
                stderr.trim()
            ));
        }

        let (hits, parse_warnings) = parse_blastn_tabular_hits(&stdout);
        if !parse_warnings.is_empty() {
            blast_outcome.warnings.extend(parse_warnings);
        }
        if !additional_warnings.is_empty() {
            blast_outcome.warnings.extend(additional_warnings);
        }
        if !limit_subjects && hits.len() > max_hits {
            blast_outcome.warnings.push(format!(
                "Complete primer search returned {} HSPs, above the configured review threshold {}; -max_target_seqs was set above the validated database sequence count",
                hits.len(), max_hits
            ));
        }
        Ok(GenomeBlastReport {
            genome_id: resolved_genome_id,
            query_length: query.len(),
            max_hits,
            task,
            blastn_executable,
            blast_db_prefix: blast_prefix,
            command: args,
            hit_count: hits.len(),
            hits,
            warnings: blast_outcome.warnings,
            stderr,
            options_override_json: None,
            effective_options_json: None,
        })
    }

    fn normalize_genome_lookup_token(raw: &str) -> String {
        let mut normalized = String::with_capacity(raw.len());
        let mut previous_was_separator = false;
        for ch in raw.trim().chars() {
            if ch.is_ascii_alphanumeric() || ch == '.' {
                normalized.push(ch.to_ascii_lowercase());
                previous_was_separator = false;
            } else if !previous_was_separator && !normalized.is_empty() {
                normalized.push(' ');
                previous_was_separator = true;
            }
        }
        normalized.trim().to_string()
    }

    fn infer_assembly_family_token(raw: &str) -> Option<String> {
        let token = raw.trim();
        if token.is_empty() {
            return None;
        }
        for chunk in token.split(|c: char| !c.is_ascii_alphanumeric() && c != '.') {
            let lower = chunk.to_ascii_lowercase();
            if lower.is_empty() {
                continue;
            }
            let core = lower
                .split_once(".p")
                .map(|(prefix, _)| prefix)
                .unwrap_or(lower.as_str())
                .trim();
            if core.is_empty() {
                continue;
            }
            let has_alpha = core.chars().any(|c| c.is_ascii_alphabetic());
            let has_digit = core.chars().any(|c| c.is_ascii_digit());
            if has_alpha && has_digit {
                return Some(core.to_string());
            }
        }
        None
    }

    fn entry_assembly_family(genome_key: &str, entry: &GenomeCatalogEntry) -> Option<String> {
        entry
            .ncbi_assembly_name
            .as_deref()
            .and_then(Self::infer_assembly_family_token)
            .or_else(|| Self::infer_assembly_family_token(genome_key))
            .or_else(|| {
                entry
                    .description
                    .as_deref()
                    .and_then(Self::infer_assembly_family_token)
            })
    }

    fn find_compatible_prepared_entries(
        &self,
        requested_key: &str,
        requested_entry: &GenomeCatalogEntry,
        requested_family: Option<&str>,
        cache_dir_override: Option<&str>,
    ) -> Result<Vec<String>, String> {
        let mut compatible: Vec<String> = vec![];
        for (candidate_key, candidate_entry) in &self.entries {
            if candidate_key == requested_key {
                continue;
            }
            if let (Some(req_tax), Some(candidate_tax)) = (
                requested_entry.ncbi_taxonomy_id,
                candidate_entry.ncbi_taxonomy_id,
            ) && req_tax != candidate_tax
            {
                continue;
            }
            if let Some(family) = requested_family {
                let candidate_family =
                    Self::entry_assembly_family(candidate_key, candidate_entry).unwrap_or_default();
                if candidate_family != family {
                    continue;
                }
            }
            if self.has_sequence_ready_install(candidate_key, cache_dir_override)? {
                compatible.push(candidate_key.clone());
            }
        }
        compatible.sort_unstable();
        compatible.dedup();
        Ok(compatible)
    }

    /// Inspect prepared compatibility options for a requested genome id.
    ///
    /// This reports whether the exact genome is prepared and, if not, which
    /// assembly-family-compatible prepared installs could be used instead.
    pub fn inspect_prepared_genome_compatibility(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<PreparedGenomeCompatibilityInspection, String> {
        let requested_key = self.resolve_entry_key(genome_id)?;
        let requested_entry = self
            .entries
            .get(&requested_key)
            .ok_or_else(|| format!("Genome '{genome_id}' is not present in the catalog"))?;
        let requested_family = Self::infer_assembly_family_token(genome_id)
            .or_else(|| Self::entry_assembly_family(&requested_key, requested_entry));
        let exact_prepared = self.has_sequence_ready_install(&requested_key, cache_dir_override)?;
        let mut compatible_prepared = self.find_compatible_prepared_entries(
            &requested_key,
            requested_entry,
            requested_family.as_deref(),
            cache_dir_override,
        )?;
        if exact_prepared {
            compatible_prepared.push(requested_key.clone());
            compatible_prepared.sort_unstable();
            compatible_prepared.dedup();
        }
        Ok(PreparedGenomeCompatibilityInspection {
            requested_genome_id: genome_id.to_string(),
            requested_catalog_key: requested_key,
            requested_family,
            exact_prepared,
            compatible_prepared_options: compatible_prepared,
        })
    }

    /// Resolve a requested genome id to a prepared local install.
    ///
    /// If the exact id is not prepared, this can fall back to a unique,
    /// assembly-compatible prepared entry (for example `GRCh38.p14` ->
    /// `Human GRCh38 Ensembl 116`). If multiple compatible prepared entries
    /// exist, this returns an error that lists explicit options.
    pub fn resolve_prepared_genome_id(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<PreparedGenomeResolution, String> {
        self.resolve_prepared_genome_id_with_policy(
            genome_id,
            cache_dir_override,
            PreparedGenomeFallbackPolicy::SingleCompatible,
        )
    }

    /// Resolve prepared genome id with explicit compatibility policy.
    ///
    /// Call this when the user/tool wants deterministic control over whether
    /// assembly-family fallback is allowed, automatic, or must stay explicit.
    pub fn resolve_prepared_genome_id_with_policy(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
        fallback_policy: PreparedGenomeFallbackPolicy,
    ) -> Result<PreparedGenomeResolution, String> {
        let inspection =
            self.inspect_prepared_genome_compatibility(genome_id, cache_dir_override)?;
        if inspection.exact_prepared {
            return Ok(PreparedGenomeResolution {
                requested_genome_id: inspection.requested_genome_id,
                resolved_genome_id: inspection.requested_catalog_key,
                fallback_warning: None,
            });
        }
        let requested_key = inspection.requested_catalog_key;
        let requested_family = inspection.requested_family;
        let compatible_prepared = inspection.compatible_prepared_options;
        if compatible_prepared.is_empty() {
            return Err(format!(
                "Genome '{genome_id}' is not prepared locally. Run PrepareGenome first."
            ));
        }
        let family_label = requested_family.unwrap_or_else(|| "same-family".to_string());
        match fallback_policy {
            PreparedGenomeFallbackPolicy::Off => Err(format!(
                "Genome '{genome_id}' is not prepared locally and compatibility fallback policy is 'off'. Compatible prepared options for assembly family '{}' are: {}. Choose one explicitly or run PrepareGenome for '{}'.",
                family_label,
                compatible_prepared.join(", "),
                requested_key
            )),
            PreparedGenomeFallbackPolicy::AlwaysExplicit => Err(format!(
                "Genome '{genome_id}' is not prepared locally. Compatibility fallback policy requires explicit selection. Compatible prepared options for assembly family '{}' are: {}. Choose one explicitly or run PrepareGenome for '{}'.",
                family_label,
                compatible_prepared.join(", "),
                requested_key
            )),
            PreparedGenomeFallbackPolicy::SingleCompatible => {
                if compatible_prepared.len() > 1 {
                    return Err(format!(
                        "Genome '{genome_id}' is not prepared locally. Compatible prepared options for assembly family '{}' are: {}. Choose one explicitly or run PrepareGenome for '{}'.",
                        family_label,
                        compatible_prepared.join(", "),
                        requested_key
                    ));
                }
                let resolved_genome_id = compatible_prepared[0].clone();
                Ok(PreparedGenomeResolution {
                    requested_genome_id: genome_id.to_string(),
                    resolved_genome_id: resolved_genome_id.clone(),
                    fallback_warning: Some(format!(
                        "Genome '{}' is not prepared; using compatible prepared genome '{}' (assembly family '{}').",
                        genome_id, resolved_genome_id, family_label
                    )),
                })
            }
        }
    }

    fn has_sequence_ready_install(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<bool, String> {
        let entry = self.entry(genome_id)?;
        let install_dir = self.install_dir(genome_id, entry, cache_dir_override);
        let manifest_path = install_dir.join("manifest.json");
        if !manifest_path.exists() {
            return Ok(false);
        }
        let manifest = Self::load_manifest(&manifest_path)?;
        Ok(Self::validate_manifest_files(&manifest).is_ok())
    }

    fn has_blast_sequence_resource_ready(
        &self,
        resource_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<bool, String> {
        let entry = self.entry(resource_id)?;
        let manifest_path = self
            .install_dir(resource_id, entry, cache_dir_override)
            .join(BLAST_SEQUENCE_RESOURCE_MANIFEST_FILE);
        if !manifest_path.exists() {
            return Ok(false);
        }
        let manifest = Self::load_blast_sequence_resource_manifest(&manifest_path)?;
        Ok(Self::validate_blast_sequence_resource_manifest(&manifest).is_ok())
    }

    fn resolve_entry_key(&self, genome_id: &str) -> Result<String, String> {
        if self.entries.contains_key(genome_id) {
            return Ok(genome_id.to_string());
        }
        let needle = Self::normalize_genome_lookup_token(genome_id);
        if needle.is_empty() {
            return Err("Genome id must not be empty".to_string());
        }
        let mut matches: Vec<String> = vec![];
        for (key, entry) in &self.entries {
            let key_match = Self::normalize_genome_lookup_token(key) == needle;
            let alias_match = self
                .entry_aliases(entry)
                .into_iter()
                .map(|value| Self::normalize_genome_lookup_token(&value))
                .any(|value| value == needle);
            if key_match || alias_match {
                matches.push(key.clone());
            }
        }
        matches.sort_unstable();
        matches.dedup();
        if matches.len() == 1 {
            return Ok(matches.remove(0));
        }
        if matches.len() > 1 {
            return Err(format!(
                "Genome alias '{}' matches multiple catalog entries: {}",
                genome_id,
                matches.join(", ")
            ));
        }
        Err(format!(
            "Genome '{genome_id}' is not present in the catalog"
        ))
    }

    /// Resolve a catalog identifier/declared alias without prepared-genome fallback.
    pub(crate) fn exact_catalog_entry(
        &self,
        genome_id: &str,
    ) -> Result<(String, &GenomeCatalogEntry), String> {
        let key = self.resolve_entry_key(genome_id)?;
        let entry = self.entry(&key)?;
        Ok((key, entry))
    }

    fn entry(&self, genome_id: &str) -> Result<&GenomeCatalogEntry, String> {
        let key = self.resolve_entry_key(genome_id)?;
        self.entries
            .get(&key)
            .ok_or_else(|| format!("Genome '{genome_id}' is not present in the catalog"))
    }

    fn install_dir(
        &self,
        genome_id: &str,
        entry: &GenomeCatalogEntry,
        cache_dir_override: Option<&str>,
    ) -> PathBuf {
        let base = self.cache_dir_path_for_entry(entry, cache_dir_override);
        base.join(sanitize_for_path(genome_id))
    }

    fn cache_dir_path_for_entry(
        &self,
        entry: &GenomeCatalogEntry,
        cache_dir_override: Option<&str>,
    ) -> PathBuf {
        let cache_dir_override = cache_dir_override
            .map(str::trim)
            .filter(|raw| !raw.is_empty());
        if let Some(raw) = cache_dir_override {
            return self.resolve_local_path(entry, raw);
        }

        let entry_cache_dir = entry
            .cache_dir
            .as_deref()
            .map(str::trim)
            .filter(|raw| !raw.is_empty());
        let configured_default = match entry_cache_dir {
            Some(DEFAULT_HELPER_GENOME_CACHE_DIR) => Some(configured_helper_genome_cache_dir()),
            Some(DEFAULT_GENOME_CACHE_DIR) | None => Some(configured_reference_genome_cache_dir()),
            Some(_) => None,
        };

        configured_default
            .map(|raw| self.resolve_local_path(entry, &raw))
            .or_else(|| entry_cache_dir.map(|raw| self.resolve_local_path(entry, raw)))
            .unwrap_or_else(|| {
                self.resolve_local_path(entry, &configured_reference_genome_cache_dir())
            })
    }

    /// Report the effective prepared-cache root that will be used for one
    /// genome/helper entry under the current override/environment setup.
    pub fn effective_cache_dir(
        &self,
        genome_id: &str,
        cache_dir_override: Option<&str>,
    ) -> Result<String, String> {
        let entry = self.entry(genome_id)?;
        Ok(self
            .cache_dir_path_for_entry(entry, cache_dir_override)
            .display()
            .to_string())
    }

    #[cfg(test)]
    fn resolve_source(
        &self,
        genome_id: &str,
        kind: &str,
        local: Option<&String>,
        remote: Option<&String>,
        entry: &GenomeCatalogEntry,
    ) -> Result<String, String> {
        self.resolve_source_with_type(genome_id, kind, local, remote, entry)
            .map(|r| r.source)
    }

    fn resolve_source_with_type(
        &self,
        genome_id: &str,
        kind: &str,
        local: Option<&String>,
        remote: Option<&String>,
        entry: &GenomeCatalogEntry,
    ) -> Result<SourceResolution, String> {
        let mut missing_local_path: Option<PathBuf> = None;
        if let Some(local_raw) = local {
            let local_path = self.resolve_local_path(entry, local_raw);
            if local_path.exists() {
                return Ok(SourceResolution {
                    source: canonical_or_display(&local_path),
                    source_type: SourceType::Local,
                });
            }
            missing_local_path = Some(local_path);
        }
        if let Some(remote_src) = remote {
            return Ok(SourceResolution {
                source: remote_src.clone(),
                source_type: classify_source_type(remote_src),
            });
        }
        if let Some(ncbi_source) = resolve_ncbi_assembly_source(kind, entry)? {
            return Ok(SourceResolution {
                source: ncbi_source,
                source_type: SourceType::NcbiAssembly,
            });
        }
        if let Some(genbank_source) = resolve_genbank_accession_source(kind, entry)? {
            return Ok(SourceResolution {
                source: genbank_source,
                source_type: SourceType::GenbankAccession,
            });
        }
        if let Some(local_path) = missing_local_path {
            return Err(format!(
                "Genome '{genome_id}' has a {kind}_local path '{}', but that file does not exist and no remote/NCBI fallback is configured",
                local_path.display()
            ));
        }
        Err(format!(
            "Genome '{genome_id}' does not provide {kind}_local/{kind}_remote and has no resolvable NCBI assembly/GenBank accession source"
        ))
    }

    fn resolve_local_path(&self, entry: &GenomeCatalogEntry, raw: &str) -> PathBuf {
        if let Some(stripped) = raw.strip_prefix("file://") {
            return PathBuf::from(stripped);
        }
        let p = Path::new(raw);
        if p.is_absolute() {
            p.to_path_buf()
        } else {
            entry
                .source_base_dir
                .as_ref()
                .unwrap_or(&self.catalog_base_dir)
                .join(p)
        }
    }

    fn load_manifest(path: &Path) -> Result<GenomeInstallManifest, String> {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("Could not read genome manifest '{}': {e}", path.display()))?;
        serde_json::from_str(&text)
            .map_err(|e| format!("Could not parse genome manifest '{}': {e}", path.display()))
    }

    fn write_manifest(path: &Path, manifest: &GenomeInstallManifest) -> Result<(), String> {
        let text = serde_json::to_string_pretty(manifest)
            .map_err(|e| format!("Could not serialize genome manifest: {e}"))?;
        fs::write(path, text)
            .map_err(|e| format!("Could not write genome manifest '{}': {e}", path.display()))
    }

    fn load_blast_sequence_resource_manifest(
        path: &Path,
    ) -> Result<BlastSequenceResourceManifest, String> {
        let text = fs::read_to_string(path).map_err(|error| {
            format!(
                "Could not read BLAST sequence resource manifest '{}': {error}",
                path.display()
            )
        })?;
        let manifest: BlastSequenceResourceManifest =
            serde_json::from_str(&text).map_err(|error| {
                format!(
                    "Could not parse BLAST sequence resource manifest '{}': {error}",
                    path.display()
                )
            })?;
        if manifest.schema != BLAST_SEQUENCE_RESOURCE_MANIFEST_SCHEMA {
            return Err(format!(
                "Unsupported BLAST sequence resource manifest schema '{}' in '{}'; expected '{}'",
                manifest.schema,
                path.display(),
                BLAST_SEQUENCE_RESOURCE_MANIFEST_SCHEMA
            ));
        }
        Ok(manifest)
    }

    fn write_blast_sequence_resource_manifest(
        path: &Path,
        manifest: &BlastSequenceResourceManifest,
    ) -> Result<(), String> {
        let text = serde_json::to_string_pretty(manifest)
            .map_err(|error| format!("Could not serialize BLAST resource manifest: {error}"))?;
        fs::write(path, text).map_err(|error| {
            format!(
                "Could not write BLAST sequence resource manifest '{}': {error}",
                path.display()
            )
        })
    }

    fn validate_blast_sequence_resource_manifest(
        manifest: &BlastSequenceResourceManifest,
    ) -> Result<(), String> {
        if !Path::new(&manifest.sequence_path).exists() {
            return Err(format!(
                "BLAST sequence resource '{}' is incomplete; missing sequence file '{}'",
                manifest.resource_id, manifest.sequence_path
            ));
        }
        Ok(())
    }

    fn validate_manifest_files(manifest: &GenomeInstallManifest) -> Result<(), String> {
        for path in [
            &manifest.sequence_path,
            &manifest.annotation_path,
            &manifest.fasta_index_path,
        ] {
            if !Path::new(path).exists() {
                return Err(format!(
                    "Genome installation is incomplete; missing file '{}'",
                    path
                ));
            }
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Default)]
struct PreparedCacheEntryArtifacts {
    cached_sources: Vec<PathBuf>,
    derived_indexes: Vec<PathBuf>,
    blast_db: Vec<PathBuf>,
}

impl PreparedCacheEntryArtifacts {
    fn stats(&self) -> Vec<PreparedCacheArtifactStat> {
        let mut stats = vec![];
        for (group, files) in [
            (
                PreparedCacheArtifactGroup::CachedSources,
                &self.cached_sources,
            ),
            (
                PreparedCacheArtifactGroup::DerivedIndexes,
                &self.derived_indexes,
            ),
            (PreparedCacheArtifactGroup::BlastDb, &self.blast_db),
        ] {
            let (bytes, count) = summarize_paths(files);
            if count > 0 {
                stats.push(PreparedCacheArtifactStat {
                    group,
                    total_size_bytes: bytes,
                    file_count: count,
                });
            }
        }
        stats
    }

    fn removable_groups_for_mode(
        &self,
        mode: PreparedCacheCleanupMode,
    ) -> Vec<PreparedCacheArtifactGroup> {
        match mode {
            PreparedCacheCleanupMode::BlastDbOnly => {
                if self.blast_db.is_empty() {
                    vec![]
                } else {
                    vec![PreparedCacheArtifactGroup::BlastDb]
                }
            }
            PreparedCacheCleanupMode::DerivedIndexesOnly => {
                let mut groups = vec![];
                if !self.derived_indexes.is_empty() {
                    groups.push(PreparedCacheArtifactGroup::DerivedIndexes);
                }
                if !self.blast_db.is_empty() {
                    groups.push(PreparedCacheArtifactGroup::BlastDb);
                }
                groups
            }
            PreparedCacheCleanupMode::SelectedPreparedInstalls
            | PreparedCacheCleanupMode::AllPreparedInCache => vec![
                PreparedCacheArtifactGroup::CachedSources,
                PreparedCacheArtifactGroup::DerivedIndexes,
                PreparedCacheArtifactGroup::BlastDb,
            ],
        }
    }
}

#[derive(Debug, Clone)]
struct PreparedCacheDiscoveredEntry {
    entry_id: String,
    classification: PreparedCacheEntryKind,
    cache_root: PathBuf,
    path: PathBuf,
    artifacts: PreparedCacheEntryArtifacts,
    manifest_path: Option<PathBuf>,
}

impl PreparedCacheDiscoveredEntry {
    fn inspection_entry(&self) -> PreparedCacheInspectionEntry {
        let artifact_stats = self.artifacts.stats();
        let total_size_bytes = artifact_stats
            .iter()
            .map(|stat| stat.total_size_bytes)
            .sum::<u64>();
        let file_count = artifact_stats
            .iter()
            .map(|stat| stat.file_count)
            .sum::<usize>();
        PreparedCacheInspectionEntry {
            entry_id: self.entry_id.clone(),
            classification: self.classification,
            cache_root: canonical_or_display(&self.cache_root),
            path: canonical_or_display(&self.path),
            artifact_stats,
            total_size_bytes,
            file_count,
        }
    }
}

/// Inspect one or more prepared-cache roots without deleting anything.
///
/// The result groups entries into manifest-backed prepared installs vs
/// orphaned remnants and summarizes artifact buckets for review UIs and CLI
/// cleanup previews.
pub fn inspect_prepared_cache_roots(
    cache_roots: &[String],
) -> Result<PreparedCacheInspectionReport, String> {
    let normalized_roots = normalize_cache_roots(cache_roots);
    let mut entries = vec![];
    for root in &normalized_roots {
        entries.extend(discover_prepared_cache_entries(root)?);
    }
    entries.sort_by(|left, right| {
        left.cache_root
            .cmp(&right.cache_root)
            .then_with(|| left.entry_id.cmp(&right.entry_id))
            .then_with(|| left.path.cmp(&right.path))
    });
    let inspection_entries = entries
        .into_iter()
        .map(|entry| entry.inspection_entry())
        .collect::<Vec<_>>();
    let total_size_bytes = inspection_entries
        .iter()
        .map(|entry| entry.total_size_bytes)
        .sum::<u64>();
    let total_file_count = inspection_entries
        .iter()
        .map(|entry| entry.file_count)
        .sum::<usize>();
    Ok(PreparedCacheInspectionReport {
        schema: "gentle.prepared_cache_inspection.v1".to_string(),
        cache_roots: normalized_roots
            .iter()
            .map(|root| canonical_or_display(root))
            .collect(),
        entry_count: inspection_entries.len(),
        total_size_bytes,
        total_file_count,
        entries: inspection_entries,
    })
}

/// Delete prepared-cache artifacts according to a deterministic cleanup mode.
///
/// Partial cleanup modes only operate on manifest-backed prepared installs;
/// full-delete modes may additionally remove orphaned remnants when the
/// request opts into that behavior.
pub fn clear_prepared_cache_roots(
    request: &PreparedCacheCleanupRequest,
) -> Result<PreparedCacheCleanupReport, String> {
    let normalized_roots = normalize_cache_roots(&request.cache_roots);
    let mut discovered = vec![];
    for root in &normalized_roots {
        discovered.extend(discover_prepared_cache_entries(root)?);
    }
    discovered.sort_by(|left, right| {
        left.cache_root
            .cmp(&right.cache_root)
            .then_with(|| left.entry_id.cmp(&right.entry_id))
            .then_with(|| left.path.cmp(&right.path))
    });

    let selected_ids = request
        .prepared_ids
        .iter()
        .map(|id| id.trim())
        .filter(|id| !id.is_empty())
        .map(|id| id.to_string())
        .collect::<Vec<_>>();
    let selected_paths = request
        .prepared_paths
        .iter()
        .map(|path| path.trim())
        .filter(|path| !path.is_empty())
        .map(|path| canonical_or_display(Path::new(path)))
        .collect::<Vec<_>>();
    if matches!(
        request.mode,
        PreparedCacheCleanupMode::BlastDbOnly
            | PreparedCacheCleanupMode::DerivedIndexesOnly
            | PreparedCacheCleanupMode::SelectedPreparedInstalls
    ) && selected_ids.is_empty()
        && selected_paths.is_empty()
    {
        return Err(format!(
            "Cleanup mode '{}' requires at least one prepared id or prepared path",
            request.mode.label()
        ));
    }

    let mut results = vec![];
    let mut removed_item_count = 0usize;
    let mut removed_bytes = 0u64;
    let mut removed_file_count = 0usize;
    for entry in discovered {
        let selected = if matches!(request.mode, PreparedCacheCleanupMode::AllPreparedInCache) {
            true
        } else {
            selected_ids.iter().any(|id| id == &entry.entry_id)
                || selected_paths
                    .iter()
                    .any(|path| paths_refer_to_same_location(Path::new(path), &entry.path))
        };
        if !selected {
            continue;
        }
        let item = cleanup_discovered_prepared_cache_entry(
            &entry,
            request.mode,
            request.include_orphaned_remnants,
        )?;
        if item.removed {
            removed_item_count += 1;
            removed_bytes = removed_bytes.saturating_add(item.removed_bytes);
            removed_file_count = removed_file_count.saturating_add(item.removed_file_count);
        }
        results.push(item);
    }
    if results.is_empty()
        && !matches!(request.mode, PreparedCacheCleanupMode::AllPreparedInCache)
        && (!selected_ids.is_empty() || !selected_paths.is_empty())
    {
        let mut selectors = vec![];
        if !selected_ids.is_empty() {
            selectors.push(format!("id(s): {}", selected_ids.join(", ")));
        }
        if !selected_paths.is_empty() {
            selectors.push(format!("path(s): {}", selected_paths.join(", ")));
        }
        return Err(format!(
            "No prepared cache entries matched requested selector(s): {}",
            selectors.join(" | ")
        ));
    }

    Ok(PreparedCacheCleanupReport {
        schema: "gentle.prepared_cache_cleanup.v1".to_string(),
        mode: request.mode,
        cache_roots: normalized_roots
            .iter()
            .map(|root| canonical_or_display(root))
            .collect(),
        selected_prepared_ids: selected_ids,
        selected_prepared_paths: selected_paths,
        include_orphaned_remnants: request.include_orphaned_remnants
            && request.mode.allows_orphaned_remnants(),
        entry_count: results.len(),
        removed_item_count,
        removed_bytes,
        removed_file_count,
        results,
    })
}

fn normalize_cache_roots(cache_roots: &[String]) -> Vec<PathBuf> {
    let mut normalized = cache_roots
        .iter()
        .map(|root| root.trim())
        .filter(|root| !root.is_empty())
        .map(PathBuf::from)
        .collect::<Vec<_>>();
    normalized.sort();
    normalized.dedup();
    normalized
}

fn discover_prepared_cache_entries(
    cache_root: &Path,
) -> Result<Vec<PreparedCacheDiscoveredEntry>, String> {
    if !cache_root.exists() {
        return Ok(vec![]);
    }
    if !cache_root.is_dir() {
        return Err(format!(
            "Prepared cache root '{}' is not a directory",
            cache_root.display()
        ));
    }
    let mut entries = vec![];
    let mut dir_entries = fs::read_dir(cache_root)
        .map_err(|e| {
            format!(
                "Could not read prepared cache root '{}': {e}",
                cache_root.display()
            )
        })?
        .flatten()
        .collect::<Vec<_>>();
    dir_entries.sort_by_key(|entry| entry.path());
    for child in dir_entries {
        let path = child.path();
        let manifest_path = path.join("manifest.json");
        if path.is_dir() && manifest_path.exists() {
            let manifest = GenomeCatalog::load_manifest(&manifest_path)?;
            let artifacts = artifacts_from_manifest(&path, &manifest, &manifest_path);
            entries.push(PreparedCacheDiscoveredEntry {
                entry_id: manifest.genome_id.clone(),
                classification: PreparedCacheEntryKind::PreparedInstall,
                cache_root: cache_root.to_path_buf(),
                path,
                artifacts,
                manifest_path: Some(manifest_path),
            });
            continue;
        }
        if let Some(artifacts) = collect_orphaned_artifacts(&path) {
            let entry_id = path
                .file_name()
                .and_then(|value| value.to_str())
                .map(|value| value.to_string())
                .unwrap_or_else(|| canonical_or_display(&path));
            entries.push(PreparedCacheDiscoveredEntry {
                entry_id,
                classification: PreparedCacheEntryKind::OrphanedRemnant,
                cache_root: cache_root.to_path_buf(),
                path,
                artifacts,
                manifest_path: None,
            });
        }
    }
    Ok(entries)
}

fn artifacts_from_manifest(
    install_dir: &Path,
    manifest: &GenomeInstallManifest,
    manifest_path: &Path,
) -> PreparedCacheEntryArtifacts {
    let mut artifacts = PreparedCacheEntryArtifacts::default();
    collect_if_exists(
        &PathBuf::from(&manifest.sequence_path),
        &mut artifacts.cached_sources,
    );
    collect_if_exists(
        &PathBuf::from(&manifest.annotation_path),
        &mut artifacts.cached_sources,
    );
    collect_if_exists(&manifest_path.to_path_buf(), &mut artifacts.cached_sources);
    collect_if_exists(
        &PathBuf::from(&manifest.fasta_index_path),
        &mut artifacts.derived_indexes,
    );
    let gene_index_path = manifest
        .gene_index_path
        .as_ref()
        .map(PathBuf::from)
        .unwrap_or_else(|| install_dir.join("genes.json"));
    collect_if_exists(&gene_index_path, &mut artifacts.derived_indexes);
    let blast_prefix = manifest
        .blast_db_prefix
        .as_deref()
        .map(PathBuf::from)
        .unwrap_or_else(|| default_blast_db_prefix(install_dir));
    artifacts.blast_db = collect_blast_index_files(&blast_prefix);
    artifacts
}

fn collect_if_exists(path: &PathBuf, out: &mut Vec<PathBuf>) {
    if path.exists() {
        out.push(path.clone());
    }
}

fn collect_orphaned_artifacts(path: &Path) -> Option<PreparedCacheEntryArtifacts> {
    let mut artifacts = PreparedCacheEntryArtifacts::default();
    let mut stack = vec![path.to_path_buf()];
    while let Some(current) = stack.pop() {
        let meta = fs::metadata(&current).ok()?;
        if meta.is_dir() {
            let children = fs::read_dir(&current).ok()?;
            for child in children.flatten() {
                stack.push(child.path());
            }
            continue;
        }
        if let Some(group) = classify_cache_artifact_file(&current) {
            match group {
                PreparedCacheArtifactGroup::CachedSources => artifacts.cached_sources.push(current),
                PreparedCacheArtifactGroup::DerivedIndexes => {
                    artifacts.derived_indexes.push(current)
                }
                PreparedCacheArtifactGroup::BlastDb => artifacts.blast_db.push(current),
            }
        }
    }
    if artifacts.cached_sources.is_empty()
        && artifacts.derived_indexes.is_empty()
        && artifacts.blast_db.is_empty()
    {
        None
    } else {
        artifacts.cached_sources.sort();
        artifacts.derived_indexes.sort();
        artifacts.blast_db.sort();
        Some(artifacts)
    }
}

fn classify_cache_artifact_file(path: &Path) -> Option<PreparedCacheArtifactGroup> {
    let name = path.file_name()?.to_str()?;
    if name == "manifest.json" || name == "sequence.fa" || name.starts_with("annotation.") {
        return Some(PreparedCacheArtifactGroup::CachedSources);
    }
    if name == "sequence.fa.fai" || name == "genes.json" {
        return Some(PreparedCacheArtifactGroup::DerivedIndexes);
    }
    let suffix = path.extension()?.to_str()?;
    if is_blast_index_suffix(suffix) {
        return Some(PreparedCacheArtifactGroup::BlastDb);
    }
    None
}

fn summarize_paths(paths: &[PathBuf]) -> (u64, usize) {
    let mut bytes = 0u64;
    let mut count = 0usize;
    for path in paths {
        if let Ok(meta) = fs::metadata(path)
            && meta.is_file()
        {
            bytes = bytes.saturating_add(meta.len());
            count += 1;
        }
    }
    (bytes, count)
}

fn cleanup_discovered_prepared_cache_entry(
    entry: &PreparedCacheDiscoveredEntry,
    mode: PreparedCacheCleanupMode,
    include_orphaned_remnants: bool,
) -> Result<PreparedCacheCleanupItemReport, String> {
    if entry.classification == PreparedCacheEntryKind::OrphanedRemnant
        && !mode.allows_orphaned_remnants()
    {
        return Ok(PreparedCacheCleanupItemReport {
            entry_id: entry.entry_id.clone(),
            classification: entry.classification,
            cache_root: canonical_or_display(&entry.cache_root),
            path: canonical_or_display(&entry.path),
            removed: false,
            removed_artifact_groups: vec![],
            removed_bytes: 0,
            removed_file_count: 0,
            skipped_reason: Some(
                "orphaned remnants can only be removed through full-delete cleanup modes"
                    .to_string(),
            ),
        });
    }
    if entry.classification == PreparedCacheEntryKind::OrphanedRemnant
        && !include_orphaned_remnants
        && matches!(mode, PreparedCacheCleanupMode::AllPreparedInCache)
    {
        return Ok(PreparedCacheCleanupItemReport {
            entry_id: entry.entry_id.clone(),
            classification: entry.classification,
            cache_root: canonical_or_display(&entry.cache_root),
            path: canonical_or_display(&entry.path),
            removed: false,
            removed_artifact_groups: vec![],
            removed_bytes: 0,
            removed_file_count: 0,
            skipped_reason: Some(
                "orphaned remnants were excluded from this cleanup request".to_string(),
            ),
        });
    }

    let mut removed_groups = vec![];
    let mut removed_bytes = 0u64;
    let mut removed_file_count = 0usize;
    match mode {
        PreparedCacheCleanupMode::BlastDbOnly => {
            if entry.classification != PreparedCacheEntryKind::PreparedInstall {
                return Ok(skipped_cleanup_item(
                    entry,
                    "partial cleanup applies only to manifest-backed prepared installs",
                ));
            }
            for path in &entry.artifacts.blast_db {
                let meta = fs::metadata(path).ok();
                remove_optional_file(path, "BLAST index")?;
                if let Some(meta) = meta {
                    removed_bytes = removed_bytes.saturating_add(meta.len());
                    if meta.is_file() {
                        removed_file_count += 1;
                    }
                }
            }
            prune_empty_ancestor_dirs(&entry.artifacts.blast_db, &entry.path);
            if let Some(manifest_path) = &entry.manifest_path {
                clear_manifest_blast_metadata(manifest_path)?;
            }
            if !entry.artifacts.blast_db.is_empty() {
                removed_groups.push(PreparedCacheArtifactGroup::BlastDb);
            }
        }
        PreparedCacheCleanupMode::DerivedIndexesOnly => {
            if entry.classification != PreparedCacheEntryKind::PreparedInstall {
                return Ok(skipped_cleanup_item(
                    entry,
                    "partial cleanup applies only to manifest-backed prepared installs",
                ));
            }
            for path in entry
                .artifacts
                .derived_indexes
                .iter()
                .chain(entry.artifacts.blast_db.iter())
            {
                let meta = fs::metadata(path).ok();
                remove_optional_file(path, "derived cache artifact")?;
                if let Some(meta) = meta {
                    removed_bytes = removed_bytes.saturating_add(meta.len());
                    if meta.is_file() {
                        removed_file_count += 1;
                    }
                }
            }
            prune_empty_ancestor_dirs(&entry.artifacts.blast_db, &entry.path);
            if let Some(manifest_path) = &entry.manifest_path {
                clear_manifest_blast_metadata(manifest_path)?;
            }
            if !entry.artifacts.derived_indexes.is_empty() {
                removed_groups.push(PreparedCacheArtifactGroup::DerivedIndexes);
            }
            if !entry.artifacts.blast_db.is_empty() {
                removed_groups.push(PreparedCacheArtifactGroup::BlastDb);
            }
        }
        PreparedCacheCleanupMode::SelectedPreparedInstalls
        | PreparedCacheCleanupMode::AllPreparedInCache => {
            let (bytes, files) = summarize_tree(&entry.path);
            removed_bytes = bytes;
            removed_file_count = files;
            if entry.path.is_dir() {
                fs::remove_dir_all(&entry.path).map_err(|e| {
                    format!(
                        "Could not remove prepared cache path '{}': {e}",
                        entry.path.display()
                    )
                })?;
            } else if entry.path.exists() {
                fs::remove_file(&entry.path).map_err(|e| {
                    format!(
                        "Could not remove prepared cache file '{}': {e}",
                        entry.path.display()
                    )
                })?;
            }
            removed_groups = entry.artifacts.removable_groups_for_mode(mode);
        }
    }
    Ok(PreparedCacheCleanupItemReport {
        entry_id: entry.entry_id.clone(),
        classification: entry.classification,
        cache_root: canonical_or_display(&entry.cache_root),
        path: canonical_or_display(&entry.path),
        removed: !removed_groups.is_empty()
            || matches!(
                mode,
                PreparedCacheCleanupMode::SelectedPreparedInstalls
                    | PreparedCacheCleanupMode::AllPreparedInCache
            ),
        removed_artifact_groups: removed_groups,
        removed_bytes,
        removed_file_count,
        skipped_reason: None,
    })
}

fn skipped_cleanup_item(
    entry: &PreparedCacheDiscoveredEntry,
    reason: &str,
) -> PreparedCacheCleanupItemReport {
    PreparedCacheCleanupItemReport {
        entry_id: entry.entry_id.clone(),
        classification: entry.classification,
        cache_root: canonical_or_display(&entry.cache_root),
        path: canonical_or_display(&entry.path),
        removed: false,
        removed_artifact_groups: vec![],
        removed_bytes: 0,
        removed_file_count: 0,
        skipped_reason: Some(reason.to_string()),
    }
}

fn summarize_tree(path: &Path) -> (u64, usize) {
    let Ok(meta) = fs::metadata(path) else {
        return (0, 0);
    };
    if meta.is_file() {
        return (meta.len(), 1);
    }
    let mut bytes = 0u64;
    let mut files = 0usize;
    let mut stack = vec![path.to_path_buf()];
    while let Some(current) = stack.pop() {
        if let Ok(read_dir) = fs::read_dir(&current) {
            for child in read_dir.flatten() {
                let child_path = child.path();
                if let Ok(meta) = fs::metadata(&child_path) {
                    if meta.is_dir() {
                        stack.push(child_path);
                    } else if meta.is_file() {
                        bytes = bytes.saturating_add(meta.len());
                        files += 1;
                    }
                }
            }
        }
    }
    (bytes, files)
}

fn clear_manifest_blast_metadata(manifest_path: &Path) -> Result<(), String> {
    let mut manifest = GenomeCatalog::load_manifest(manifest_path)?;
    manifest.blast_index_executable = None;
    manifest.blast_indexed_at_unix_ms = None;
    GenomeCatalog::write_manifest(manifest_path, &manifest)
}

fn prune_empty_ancestor_dirs(paths: &[PathBuf], stop_at: &Path) {
    for path in paths {
        let mut current = path.parent();
        while let Some(dir) = current {
            if dir == stop_at {
                break;
            }
            let is_empty = fs::read_dir(dir)
                .ok()
                .map(|mut iter| iter.next().is_none())
                .unwrap_or(false);
            if !is_empty {
                break;
            }
            let _ = fs::remove_dir(dir);
            current = dir.parent();
        }
    }
}

fn now_unix_ms() -> u128 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_millis())
        .unwrap_or(0)
}

fn prepare_activity_status_path(install_dir: &Path) -> PathBuf {
    install_dir.join(PREPARE_ACTIVITY_STATUS_FILE)
}

fn prepare_activity_lock_path(install_dir: &Path) -> PathBuf {
    install_dir.join(PREPARE_ACTIVITY_LOCK_FILE)
}

fn load_prepare_activity_status(path: &Path) -> Result<PrepareGenomeActivityStatus, String> {
    let text = fs::read_to_string(path).map_err(|e| {
        format!(
            "Could not read prepare-activity status '{}': {e}",
            path.display()
        )
    })?;
    serde_json::from_str(&text).map_err(|e| {
        format!(
            "Could not parse prepare-activity status '{}': {e}",
            path.display()
        )
    })
}

fn write_prepare_activity_status(
    path: &Path,
    status: &PrepareGenomeActivityStatus,
) -> Result<(), String> {
    let parent = path.parent().ok_or_else(|| {
        format!(
            "Prepare-activity path '{}' has no parent directory",
            path.display()
        )
    })?;
    fs::create_dir_all(parent).map_err(|e| {
        format!(
            "Could not create prepare-activity parent dir '{}': {e}",
            parent.display()
        )
    })?;
    let text = serde_json::to_string_pretty(status)
        .map_err(|e| format!("Could not serialize prepare-activity status: {e}"))?;
    let mut tmp = NamedTempFile::new_in(parent).map_err(|e| {
        format!(
            "Could not create temporary prepare-activity status in '{}': {e}",
            parent.display()
        )
    })?;
    tmp.write_all(text.as_bytes()).map_err(|e| {
        format!(
            "Could not write temporary prepare-activity status in '{}': {e}",
            parent.display()
        )
    })?;
    tmp.flush().map_err(|e| {
        format!(
            "Could not flush temporary prepare-activity status in '{}': {e}",
            parent.display()
        )
    })?;
    tmp.persist(path).map_err(|e| {
        format!(
            "Could not activate prepare-activity status '{}': {}",
            path.display(),
            e.error
        )
    })?;
    Ok(())
}

fn write_prepare_activity_lock(
    path: &Path,
    status: &PrepareGenomeActivityStatus,
) -> Result<(), String> {
    let text = serde_json::to_string_pretty(status)
        .map_err(|e| format!("Could not serialize prepare-activity lock: {e}"))?;
    fs::write(path, text).map_err(|e| {
        format!(
            "Could not update prepare-activity lock '{}': {e}",
            path.display()
        )
    })
}

fn create_prepare_activity_lock(
    path: &Path,
    status: &PrepareGenomeActivityStatus,
) -> Result<bool, String> {
    let parent = path.parent().ok_or_else(|| {
        format!(
            "Prepare-activity lock '{}' has no parent directory",
            path.display()
        )
    })?;
    fs::create_dir_all(parent).map_err(|e| {
        format!(
            "Could not create prepare-activity lock parent dir '{}': {e}",
            parent.display()
        )
    })?;
    let text = serde_json::to_string_pretty(status)
        .map_err(|e| format!("Could not serialize prepare-activity lock: {e}"))?;
    match OpenOptions::new().write(true).create_new(true).open(path) {
        Ok(mut file) => {
            file.write_all(text.as_bytes()).map_err(|e| {
                format!(
                    "Could not write prepare-activity lock '{}': {e}",
                    path.display()
                )
            })?;
            file.flush().map_err(|e| {
                format!(
                    "Could not flush prepare-activity lock '{}': {e}",
                    path.display()
                )
            })?;
            Ok(true)
        }
        Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => Ok(false),
        Err(error) => Err(format!(
            "Could not create prepare-activity lock '{}': {error}",
            path.display()
        )),
    }
}

fn remove_prepare_activity_status(path: &Path) {
    let _ = fs::remove_file(path);
}

fn remove_prepare_activity_lock(path: &Path) {
    let _ = fs::remove_file(path);
}

fn prepare_activity_is_stale(status: &PrepareGenomeActivityStatus, now: u128) -> bool {
    if status.lifecycle_status != "running" {
        return false;
    }
    now.saturating_sub(status.updated_at_unix_ms) > PREPARE_ACTIVITY_STALE_AFTER_MS
}

#[cfg(unix)]
fn prepare_activity_owner_pid_is_running(pid: u32) -> Option<bool> {
    if pid == 0 {
        return None;
    }
    Command::new("ps")
        .arg("-p")
        .arg(pid.to_string())
        .arg("-o")
        .arg("pid=")
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .ok()
        .map(|status| status.success())
}

#[cfg(not(unix))]
fn prepare_activity_owner_pid_is_running(_pid: u32) -> Option<bool> {
    None
}

fn prepare_activity_owner_pid_stale_reason(status: &PrepareGenomeActivityStatus) -> Option<String> {
    if status.lifecycle_status != "running" {
        return None;
    }
    let pid = status.owner_pid?;
    match prepare_activity_owner_pid_is_running(pid) {
        Some(false) => Some(format!(
            "Prepare activity owner_pid {pid} is no longer running and is treated as stale"
        )),
        Some(true) | None => None,
    }
}

fn mark_prepare_activity_stale(
    status_path: &Path,
    lock_path: &Path,
    mut status: PrepareGenomeActivityStatus,
    reason: &str,
) -> PrepareGenomeActivityStatus {
    let now = now_unix_ms();
    status.lifecycle_status = "stale".to_string();
    status.last_error = Some(reason.to_string());
    status.finished_at_unix_ms = Some(now);
    let _ = write_prepare_activity_status(status_path, &status);
    remove_prepare_activity_lock(lock_path);
    status
}

fn inspect_prepare_activity_status_paths(
    status_path: &Path,
    lock_path: &Path,
) -> Result<Option<PrepareGenomeActivityStatus>, String> {
    let status_exists = status_path.exists();
    let lock_exists = lock_path.exists();
    if !status_exists && !lock_exists {
        return Ok(None);
    }
    let status = if status_exists {
        load_prepare_activity_status(status_path)?
    } else if lock_exists {
        load_prepare_activity_status(lock_path)?
    } else {
        return Ok(None);
    };
    if status.lifecycle_status == "running" {
        if !lock_exists {
            return Ok(Some(mark_prepare_activity_stale(
                status_path,
                lock_path,
                status,
                "Prepare activity lost its active lock and is treated as stale",
            )));
        }
        if let Some(reason) = prepare_activity_owner_pid_stale_reason(&status) {
            return Ok(Some(mark_prepare_activity_stale(
                status_path,
                lock_path,
                status,
                &reason,
            )));
        }
        if prepare_activity_is_stale(&status, now_unix_ms()) {
            return Ok(Some(mark_prepare_activity_stale(
                status_path,
                lock_path,
                status,
                "Prepare activity heartbeat is stale and can be retried safely",
            )));
        }
    } else if lock_exists {
        remove_prepare_activity_lock(lock_path);
    }
    Ok(Some(status))
}

#[derive(Debug)]
enum PrepareGenomeActivityStart {
    Acquired(PrepareGenomeActivityTracker),
    Running(PrepareGenomeActivityStatus),
}

#[derive(Debug, Clone)]
struct PrepareGenomeActivityTracker {
    status_path: PathBuf,
    lock_path: PathBuf,
    status: PrepareGenomeActivityStatus,
}

impl PrepareGenomeActivityTracker {
    fn start(
        install_dir: &Path,
        genome_id: &str,
        mode: PrepareGenomeMode,
    ) -> Result<PrepareGenomeActivityStart, String> {
        let status_path = prepare_activity_status_path(install_dir);
        let lock_path = prepare_activity_lock_path(install_dir);
        if let Some(existing) = inspect_prepare_activity_status_paths(&status_path, &lock_path)?
            && existing.lifecycle_status == "running"
        {
            return Ok(PrepareGenomeActivityStart::Running(existing));
        }
        let now = now_unix_ms();
        let tracker = Self {
            status: PrepareGenomeActivityStatus {
                genome_id: genome_id.to_string(),
                status_path: canonical_or_display(&status_path),
                lock_path: Some(canonical_or_display(&lock_path)),
                lifecycle_status: "running".to_string(),
                prepare_mode: mode.label().to_string(),
                phase: Some("queued".to_string()),
                item: None,
                bytes_done: 0,
                bytes_total: None,
                percent: Some(0.0),
                step_id: None,
                step_label: None,
                started_at_unix_ms: now,
                updated_at_unix_ms: now,
                finished_at_unix_ms: None,
                last_error: None,
                owner_pid: Some(std::process::id()),
            },
            status_path,
            lock_path,
        };
        if !create_prepare_activity_lock(&tracker.lock_path, &tracker.status)? {
            if let Some(existing) =
                inspect_prepare_activity_status_paths(&tracker.status_path, &tracker.lock_path)?
                && existing.lifecycle_status == "running"
            {
                return Ok(PrepareGenomeActivityStart::Running(existing));
            }
            return Err(format!(
                "Could not acquire a fresh prepare-activity lock for '{}'",
                genome_id
            ));
        }
        tracker.write_best_effort();
        Ok(PrepareGenomeActivityStart::Acquired(tracker))
    }

    fn update_progress(&mut self, progress: &PrepareGenomeProgress) {
        self.status.lifecycle_status = "running".to_string();
        self.status.phase = Some(progress.phase.clone());
        self.status.item = Some(progress.item.clone());
        self.status.bytes_done = progress.bytes_done;
        self.status.bytes_total = progress.bytes_total;
        self.status.percent = progress.percent;
        self.status.step_id = progress.step_id;
        self.status.step_label = progress.step_label.clone();
        self.status.updated_at_unix_ms = now_unix_ms();
        self.status.finished_at_unix_ms = None;
        self.status.last_error = None;
        self.write_best_effort();
    }

    fn finish_failure(&mut self, error: &str) {
        self.status.lifecycle_status = if is_prepare_cancelled_error(error) {
            "cancelled".to_string()
        } else {
            "failed".to_string()
        };
        self.status.updated_at_unix_ms = now_unix_ms();
        self.status.finished_at_unix_ms = Some(self.status.updated_at_unix_ms);
        self.status.last_error = Some(error.to_string());
        self.write_best_effort();
        remove_prepare_activity_lock(&self.lock_path);
    }

    fn finish_success(&mut self) {
        remove_prepare_activity_status(&self.status_path);
        remove_prepare_activity_lock(&self.lock_path);
    }

    fn write_best_effort(&self) {
        let _ = write_prepare_activity_status(&self.status_path, &self.status);
        let _ = write_prepare_activity_lock(&self.lock_path, &self.status);
    }
}

fn canonical_or_display(path: &Path) -> String {
    fs::canonicalize(path)
        .unwrap_or_else(|_| path.to_path_buf())
        .to_string_lossy()
        .into_owned()
}

pub(crate) fn paths_refer_to_same_location(left: &Path, right: &Path) -> bool {
    if left == right {
        return true;
    }
    match (fs::canonicalize(left), fs::canonicalize(right)) {
        (Ok(left_canonical), Ok(right_canonical)) => left_canonical == right_canonical,
        _ => false,
    }
}

/// Return whether an error string originated from cooperative prepare
/// cancellation.
pub fn is_prepare_cancelled_error(message: &str) -> bool {
    message.contains(PREPARE_CANCELLED_BY_CALLER)
}

fn prepare_cancelled_error(context: &str) -> String {
    format!("{PREPARE_CANCELLED_BY_CALLER}: {context}")
}

/// Return whether an error string originated from cooperative BLAST
/// cancellation.
pub fn is_blast_cancelled_error(message: &str) -> bool {
    message.contains(BLAST_CANCELLED_BY_CALLER)
}

fn blast_cancelled_error(context: &str) -> String {
    format!("{BLAST_CANCELLED_BY_CALLER}: {context}")
}

/// Map legacy/free-form progress phase strings onto stable step identifiers.
pub fn prepare_genome_step_id_for_phase(phase: &str) -> Option<PrepareGenomeStepId> {
    match phase {
        "download_sequence" | "reuse_sequence" => Some(PrepareGenomeStepId::Sequence),
        "download_annotation" | "reuse_annotation" => Some(PrepareGenomeStepId::Annotation),
        "index_fasta" => Some(PrepareGenomeStepId::FastaIndex),
        "index_genes" | "reuse_gene_index" => Some(PrepareGenomeStepId::GeneIndex),
        "index_transcripts" | "reuse_transcript_index" => {
            Some(PrepareGenomeStepId::TranscriptIndex)
        }
        "index_blast" => Some(PrepareGenomeStepId::BlastIndex),
        "reset_indexes" => Some(PrepareGenomeStepId::ResetIndexes),
        _ => None,
    }
}

fn build_prepare_genome_plan_step(
    step_id: PrepareGenomeStepId,
    operation_summary: impl Into<String>,
    determinate_hint: bool,
) -> PrepareGenomePlanStep {
    PrepareGenomePlanStep {
        step_id,
        label: step_id.label().to_string(),
        operation_summary: operation_summary.into(),
        determinate_hint,
    }
}

fn prepare_genome_progress(
    genome_id: &str,
    phase: &str,
    item: impl Into<String>,
    bytes_done: u64,
    bytes_total: Option<u64>,
    percent: Option<f64>,
) -> PrepareGenomeProgress {
    let step_id = prepare_genome_step_id_for_phase(phase);
    PrepareGenomeProgress {
        genome_id: genome_id.to_string(),
        phase: phase.to_string(),
        item: item.into(),
        bytes_done,
        bytes_total,
        percent,
        step_id,
        step_label: step_id.map(|id| id.label().to_string()),
    }
}

fn forward_prepare_progress(
    on_progress: &mut dyn FnMut(PrepareGenomeProgress) -> bool,
    progress: PrepareGenomeProgress,
) -> Result<(), String> {
    if on_progress(progress) {
        Ok(())
    } else {
        Err(prepare_cancelled_error("progress callback"))
    }
}

fn summarize_annotation_parse_warnings(report: &AnnotationParseReport) -> Vec<String> {
    let mut warnings: Vec<String> = vec![];
    if report.malformed_lines == 0 {
        return warnings;
    }
    warnings.push(format!(
        "Annotation parse for '{}' skipped {} malformed line(s) while extracting genes (source={}, total_lines={})",
        report.path,
        report.malformed_lines,
        report.source_format,
        report.total_lines
    ));
    for issue in &report.issue_examples {
        warnings.push(format!(
            "Annotation parse issue at line {}: {} | {}",
            issue.line, issue.reason, issue.context
        ));
    }
    if report.truncated_issue_count > 0 {
        warnings.push(format!(
            "{} additional malformed annotation line(s) omitted from warning output",
            report.truncated_issue_count
        ));
    }
    warnings
}

fn compute_file_sha1(path: &Path) -> Result<Option<String>, String> {
    match crate::external_checksums::compute_sha1_with_external_tool(path) {
        Ok(digest) => Ok(Some(digest.value)),
        Err(error) if error.allows_unverified_fallback() => Ok(None),
        Err(error) => Err(format!(
            "Could not compute legacy SHA-1 for genome file '{}': {error}",
            path.display()
        )),
    }
}

fn ensure_manifest_file_checksum(
    slot: &mut Option<String>,
    path: &Path,
    label: &str,
) -> Result<bool, String> {
    let actual = compute_file_sha1(path)?;
    match slot {
        Some(expected) => {
            let Some(actual) = actual else {
                return Ok(false);
            };
            let expected_norm = expected.trim().to_ascii_lowercase();
            if expected_norm != actual {
                return Err(format!(
                    "Integrity check failed for {} file '{}': expected sha1 {}, got {}",
                    label,
                    path.display(),
                    expected,
                    actual
                ));
            }
            Ok(false)
        }
        None => {
            if let Some(actual) = actual {
                *slot = Some(actual);
                Ok(true)
            } else {
                Ok(false)
            }
        }
    }
}

fn ensure_manifest_checksums(manifest: &mut GenomeInstallManifest) -> Result<bool, String> {
    let mut changed = false;
    changed |= ensure_manifest_file_checksum(
        &mut manifest.sequence_sha1,
        Path::new(&manifest.sequence_path),
        "sequence",
    )?;
    changed |= ensure_manifest_file_checksum(
        &mut manifest.annotation_sha1,
        Path::new(&manifest.annotation_path),
        "annotation",
    )?;
    Ok(changed)
}

fn sanitize_for_path(s: &str) -> String {
    let mut out = String::new();
    for c in s.chars() {
        if c.is_ascii_alphanumeric() {
            out.push(c.to_ascii_lowercase());
        } else if matches!(c, ' ' | '-' | '_' | '.') && !out.ends_with('_') {
            out.push('_');
        }
    }
    let trimmed = out.trim_matches('_');
    if trimmed.is_empty() {
        "genome".to_string()
    } else {
        trimmed.to_string()
    }
}

fn resolve_ncbi_assembly_source(
    kind: &str,
    entry: &GenomeCatalogEntry,
) -> Result<Option<String>, String> {
    let accession = entry
        .ncbi_assembly_accession
        .as_ref()
        .map(|v| v.trim())
        .filter(|v| !v.is_empty());
    let assembly_name = entry
        .ncbi_assembly_name
        .as_ref()
        .map(|v| v.trim())
        .filter(|v| !v.is_empty());
    match (accession, assembly_name) {
        (None, None) => Ok(None),
        (Some(_), None) | (None, Some(_)) => Err(
            "NCBI assembly source requires both 'ncbi_assembly_accession' and 'ncbi_assembly_name'"
                .to_string(),
        ),
        (Some(accession), Some(assembly_name)) => {
            let normalized_accession = accession.trim().to_ascii_uppercase();
            let normalized_assembly_name = normalize_ncbi_assembly_name(assembly_name);
            let base =
                build_ncbi_assembly_ftp_base(&normalized_accession, &normalized_assembly_name)?;
            let suffix = match kind {
                "sequence" => "_genomic.fna.gz",
                "annotation" => "_genomic.gff.gz",
                _ => return Err(format!("Unsupported NCBI assembly source kind '{kind}'")),
            };
            Ok(Some(format!(
                "{base}/{}_{}{}",
                normalized_accession, normalized_assembly_name, suffix
            )))
        }
    }
}

fn resolve_genbank_accession_source(
    kind: &str,
    entry: &GenomeCatalogEntry,
) -> Result<Option<String>, String> {
    let accession = entry
        .genbank_accession
        .as_ref()
        .map(|v| v.trim())
        .filter(|v| !v.is_empty());
    let Some(raw_accession) = accession else {
        return Ok(None);
    };
    let accession = validate_genbank_accession(raw_accession)?;
    let rettype = match kind {
        "sequence" => "fasta",
        // Keep complete features/parts for vector-oriented annotation searches.
        "annotation" => "gbwithparts",
        _ => {
            return Err(format!(
                "Unsupported GenBank accession source kind '{kind}'"
            ));
        }
    };
    Ok(Some(build_genbank_efetch_url(&accession, rettype)))
}

pub(crate) fn validate_genbank_accession(raw: &str) -> Result<String, String> {
    let value = raw.trim();
    if value.is_empty() {
        return Err("GenBank accession is empty".to_string());
    }
    if is_unpublished_genbank_placeholder(value) {
        return Err(format!(
            "GenBank accession '{value}' is marked as unpublished/local-only and cannot be fetched remotely"
        ));
    }
    let first = value.chars().next().unwrap_or_default();
    if !first.is_ascii_alphabetic() {
        return Err(format!(
            "Invalid GenBank accession '{value}' (must start with an ASCII letter)"
        ));
    }
    if !value
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '.' | '-'))
    {
        return Err(format!(
            "Invalid GenBank accession '{value}' (allowed characters: A-Z, 0-9, '_', '.', '-')"
        ));
    }
    Ok(value.to_string())
}

fn is_unpublished_genbank_placeholder(raw: &str) -> bool {
    let upper = raw.trim().to_ascii_uppercase();
    matches!(
        upper.as_str(),
        "LOCAL_UNPUBLISHED" | "NOT_UPLOADED_TO_GENBANK" | "NOT_UPLOADED"
    )
}

pub(crate) fn build_genbank_efetch_url(accession: &str, rettype: &str) -> String {
    let override_url = std::env::var(NCBI_EFETCH_ENV_VAR)
        .ok()
        .map(|v| v.trim().to_string())
        .filter(|v| !v.is_empty());
    if let Some(template) = override_url {
        if template.contains("{accession}")
            || template.contains("{rettype}")
            || template.contains("{db}")
        {
            return template
                .replace("{accession}", accession)
                .replace("{rettype}", rettype)
                .replace("{db}", "nuccore");
        }
        let sep = if template.contains('?') { "&" } else { "?" };
        return format!("{template}{sep}db=nuccore&id={accession}&rettype={rettype}&retmode=text");
    }
    format!(
        "{DEFAULT_NCBI_EFETCH_ENDPOINT}?db=nuccore&id={accession}&rettype={rettype}&retmode=text"
    )
}

fn build_ncbi_assembly_ftp_base(accession: &str, assembly_name: &str) -> Result<String, String> {
    let normalized_accession = accession.trim().to_ascii_uppercase();
    let Some((prefix, rest)) = normalized_accession.split_once('_') else {
        return Err(format!(
            "Invalid NCBI assembly accession '{accession}' (expected GCA_/GCF_ prefix)"
        ));
    };
    if prefix != "GCA" && prefix != "GCF" {
        return Err(format!(
            "Invalid NCBI assembly accession '{accession}' (expected GCA_/GCF_ prefix)"
        ));
    }
    let Some((digits, version)) = rest.split_once('.') else {
        return Err(format!(
            "Invalid NCBI assembly accession '{accession}' (expected version suffix like '.2')"
        ));
    };
    if digits.is_empty()
        || !digits.chars().all(|c| c.is_ascii_digit())
        || version.is_empty()
        || !version.chars().all(|c| c.is_ascii_digit())
    {
        return Err(format!(
            "Invalid NCBI assembly accession '{accession}' (non-numeric accession/version segment)"
        ));
    }
    let mut padded_digits = digits.to_string();
    let rem = padded_digits.len() % 3;
    if rem != 0 {
        padded_digits = format!("{}{}", "0".repeat(3 - rem), padded_digits);
    }
    let segments: Vec<String> = padded_digits
        .as_bytes()
        .chunks(3)
        .map(|chunk| String::from_utf8_lossy(chunk).to_string())
        .collect();
    let assembly_name = normalize_ncbi_assembly_name(assembly_name);
    if assembly_name.is_empty() || assembly_name.contains('/') || assembly_name.contains('\\') {
        return Err(format!(
            "Invalid NCBI assembly name '{assembly_name}' for accession '{accession}'"
        ));
    }
    Ok(format!(
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/{}/{}/{}_{}",
        prefix,
        segments.join("/"),
        normalized_accession,
        assembly_name
    ))
}

fn normalize_ncbi_assembly_name(assembly_name: &str) -> String {
    assembly_name
        .trim()
        .chars()
        .map(|c| if c.is_whitespace() { '_' } else { c })
        .collect::<String>()
}

fn classify_source_type_label(source: &str) -> &'static str {
    source_type_label(classify_source_type(source))
}

fn source_type_label(source_type: SourceType) -> &'static str {
    match source_type {
        SourceType::Local => "local",
        SourceType::NcbiAssembly => "ncbi_assembly",
        SourceType::GenbankAccession => "genbank_accession",
        SourceType::RemoteHttp => "remote_http",
    }
}

fn classify_source_type(source: &str) -> SourceType {
    if !is_http_source(source) {
        return SourceType::Local;
    }
    let lower = source.to_ascii_lowercase();
    if lower.contains("entrez/eutils/efetch.fcgi")
        && lower.contains("db=nuccore")
        && lower.contains("rettype=")
    {
        return SourceType::GenbankAccession;
    }
    if lower.contains("ftp.ncbi.nlm.nih.gov/genomes/all/") && lower.contains("_genomic.") {
        return SourceType::NcbiAssembly;
    }
    SourceType::RemoteHttp
}

fn summarize_fasta_index(index: &HashMap<String, FastaIndexEntry>) -> PreparedSequenceCacheSummary {
    let mut contigs = index
        .iter()
        .map(|(name, entry)| (name.clone(), entry.length))
        .collect::<Vec<_>>();
    contigs.sort_by(|left, right| right.1.cmp(&left.1).then(left.0.cmp(&right.0)));
    let total_span_bp = contigs
        .iter()
        .fold(0u64, |acc, (_, length)| acc.saturating_add(*length));
    let (longest_contig, longest_contig_bp) = contigs
        .first()
        .map(|(name, length)| (Some(name.clone()), Some(*length)))
        .unwrap_or((None, None));
    PreparedSequenceCacheSummary {
        contig_count: contigs.len(),
        total_span_bp,
        longest_contig,
        longest_contig_bp,
        contig_preview: contigs
            .iter()
            .take(8)
            .map(|(name, _)| name.clone())
            .collect(),
    }
}

fn validate_annotation_gene_contigs_against_fasta_index(
    genome_id: &str,
    fasta_index: &HashMap<String, FastaIndexEntry>,
    gene_records: &[GenomeGeneRecord],
    sequence_path: &Path,
    fasta_index_path: &Path,
    gene_index_path: &Path,
) -> Result<(), String> {
    let mut referenced_contigs = gene_records
        .iter()
        .map(|gene| gene.chromosome.trim())
        .filter(|chromosome| !chromosome.is_empty())
        .map(|chromosome| chromosome.to_string())
        .collect::<Vec<_>>();
    if referenced_contigs.is_empty() {
        return Ok(());
    }
    referenced_contigs.sort_unstable();
    referenced_contigs.dedup();

    let mut missing = referenced_contigs
        .iter()
        .filter(|chromosome| {
            !fasta_index
                .keys()
                .any(|candidate| chromosome_names_match(candidate, chromosome))
        })
        .cloned()
        .collect::<Vec<_>>();
    if missing.is_empty() {
        return Ok(());
    }

    missing.sort_unstable();
    let preview_items = missing.iter().take(12).cloned().collect::<Vec<_>>();
    let hidden = missing.len().saturating_sub(preview_items.len());
    let mut preview = preview_items.join(", ");
    if hidden > 0 {
        preview.push_str(&format!(", ... (+{hidden} more)"));
    }
    Err(format!(
        "Prepared genome '{}' is inconsistent: annotation gene index '{}' references contigs \
missing from prepared sequence '{}' (missing {} of {} gene-bearing contigs: {}). FASTA \
index='{}'. This often indicates truncated gzip decode, mismatched sequence/annotation \
sources, or stale cache. Reindex reuses cached sequence/annotation files and cannot repair \
this prepared install; reinstall from sources as the next step, or verify the configured \
sources.",
        genome_id,
        gene_index_path.display(),
        sequence_path.display(),
        missing.len(),
        referenced_contigs.len(),
        preview,
        fasta_index_path.display()
    ))
}

fn has_non_empty(value: &Option<String>) -> bool {
    value
        .as_ref()
        .map(|v| !v.trim().is_empty())
        .unwrap_or(false)
}

const ESTIMATED_DOUBLE_STRANDED_DNA_DA_PER_BP: f64 = 617.96;
const ESTIMATED_DOUBLE_STRANDED_DNA_DA_TERMINAL: f64 = 36.04;

fn estimate_double_stranded_dna_mass_da(length_bp: usize) -> Option<f64> {
    if length_bp == 0 {
        None
    } else {
        Some(
            (length_bp as f64) * ESTIMATED_DOUBLE_STRANDED_DNA_DA_PER_BP
                + ESTIMATED_DOUBLE_STRANDED_DNA_DA_TERMINAL,
        )
    }
}

fn allows_metadata_only_catalog_entry(entry: &GenomeCatalogEntry) -> bool {
    has_non_empty(&entry.sequence_availability)
        && has_non_empty(&entry.redistribution_status)
        && entry.usable_as_empty_backbone.is_some()
}

fn has_catalog_sequence_source(entry: &GenomeCatalogEntry) -> bool {
    let has_assembly_accession = has_non_empty(&entry.ncbi_assembly_accession);
    let has_assembly_name = has_non_empty(&entry.ncbi_assembly_name);
    has_non_empty(&entry.sequence_local)
        || has_non_empty(&entry.sequence_remote)
        || (has_assembly_accession && has_assembly_name)
        || has_non_empty(&entry.genbank_accession)
}

fn has_catalog_annotation_source(entry: &GenomeCatalogEntry) -> bool {
    let has_assembly_accession = has_non_empty(&entry.ncbi_assembly_accession);
    let has_assembly_name = has_non_empty(&entry.ncbi_assembly_name);
    has_non_empty(&entry.annotations_local)
        || has_non_empty(&entry.annotations_remote)
        || (has_assembly_accession && has_assembly_name)
        || has_non_empty(&entry.genbank_accession)
}

fn is_metadata_only_catalog_entry(entry: &GenomeCatalogEntry) -> bool {
    allows_metadata_only_catalog_entry(entry)
        && !has_catalog_sequence_source(entry)
        && !has_catalog_annotation_source(entry)
}

fn validate_catalog_entries(
    catalog_path: &str,
    entries: &HashMap<String, GenomeCatalogEntry>,
) -> Result<(), String> {
    let mut errors: Vec<String> = vec![];
    for (genome_id, entry) in entries {
        let mut entry_errors: Vec<String> = vec![];
        let has_assembly_accession = has_non_empty(&entry.ncbi_assembly_accession);
        let has_assembly_name = has_non_empty(&entry.ncbi_assembly_name);
        let has_assembly = has_assembly_accession && has_assembly_name;
        if has_assembly_accession != has_assembly_name {
            entry_errors.push(
                "NCBI assembly source requires both 'ncbi_assembly_accession' and 'ncbi_assembly_name'"
                    .to_string(),
            );
        }

        let genbank_accession = entry
            .genbank_accession
            .as_ref()
            .map(|v| v.trim())
            .filter(|v| !v.is_empty());
        if has_assembly && genbank_accession.is_some() {
            entry_errors.push(
                "Entry cannot declare both NCBI assembly fields and 'genbank_accession'"
                    .to_string(),
            );
        }

        let local_unpublished = entry.local_variant_unpublished.unwrap_or(false);
        if let Some(accession) = genbank_accession {
            if is_unpublished_genbank_placeholder(accession) {
                if !local_unpublished {
                    entry_errors.push(
                        "Placeholder 'genbank_accession' requires 'local_variant_unpublished: true'"
                            .to_string(),
                    );
                }
                if has_non_empty(&entry.sequence_remote)
                    || has_non_empty(&entry.annotations_remote)
                    || has_assembly
                {
                    entry_errors.push(
                        "Placeholder 'genbank_accession' cannot be combined with remote/assembly sources"
                            .to_string(),
                    );
                }
                if !has_non_empty(&entry.sequence_local) && !has_non_empty(&entry.annotations_local)
                {
                    entry_errors.push(
                        "Placeholder 'genbank_accession' requires local sequence/annotation paths"
                            .to_string(),
                    );
                }
            } else if let Err(e) = validate_genbank_accession(accession) {
                entry_errors.push(e);
            } else if local_unpublished {
                entry_errors.push(
                    "'local_variant_unpublished: true' requires placeholder 'genbank_accession'"
                        .to_string(),
                );
            }
        } else if local_unpublished {
            entry_errors.push(
                "'local_variant_unpublished: true' requires placeholder 'genbank_accession'"
                    .to_string(),
            );
        }

        let has_sequence_source = has_non_empty(&entry.sequence_local)
            || has_non_empty(&entry.sequence_remote)
            || has_assembly
            || genbank_accession.is_some();
        let has_annotation_source = has_non_empty(&entry.annotations_local)
            || has_non_empty(&entry.annotations_remote)
            || has_assembly
            || genbank_accession.is_some();
        let metadata_only_candidate = allows_metadata_only_catalog_entry(entry);
        let sequence_only_blast_resource = entry.blast_index_kind.is_some();

        if !has_sequence_source && !metadata_only_candidate {
            entry_errors.push(
                "Missing sequence source: provide sequence_local/sequence_remote or NCBI assembly/GenBank accession fields"
                    .to_string(),
            );
        }
        if !has_annotation_source && !metadata_only_candidate && !sequence_only_blast_resource {
            entry_errors.push(
                "Missing annotation source: provide annotations_local/annotations_remote or NCBI assembly/GenBank accession fields"
                    .to_string(),
            );
        }
        if let Some(length_bp) = entry.nucleotide_length_bp
            && length_bp == 0
        {
            entry_errors.push(
                "'nucleotide_length_bp' must be a positive integer when provided".to_string(),
            );
        }
        if let Some(mass_da) = entry.molecular_mass_da
            && (!mass_da.is_finite() || mass_da <= 0.0)
        {
            entry_errors.push(
                "'molecular_mass_da' must be a finite positive number when provided".to_string(),
            );
        }
        if let Some(template) = entry.ensembl_template.as_ref() {
            if normalize_ensembl_template(template).is_none() {
                entry_errors.push(
                    "'ensembl_template' requires provider='ensembl', collection='vertebrates|metazoa', non-empty species_dir/file_stem, and release >= 1"
                        .to_string(),
                );
            }
            if !has_non_empty(&entry.sequence_remote) || !has_non_empty(&entry.annotations_remote) {
                entry_errors.push(
                    "'ensembl_template' entries must also keep explicit 'sequence_remote' and 'annotations_remote' URLs"
                        .to_string(),
                );
            }
        }
        if let Some(expectation) = entry.sequence_expectation.as_ref() {
            validate_helper_vector_sequence_expectation(
                genbank_accession,
                expectation,
                &mut entry_errors,
            );
        }

        for err in entry_errors {
            errors.push(format!("{genome_id}: {err}"));
        }
    }
    if errors.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "Could not validate genome catalog '{catalog_path}':\n- {}",
            errors.join("\n- ")
        ))
    }
}

fn validate_helper_vector_sequence_expectation(
    catalog_accession: Option<&str>,
    expectation: &HelperVectorSequenceExpectation,
    errors: &mut Vec<String>,
) {
    if expectation.schema != HELPER_VECTOR_SEQUENCE_EXPECTATION_SCHEMA {
        errors.push(format!(
            "'sequence_expectation.schema' must be '{}'",
            HELPER_VECTOR_SEQUENCE_EXPECTATION_SCHEMA
        ));
    }
    for (field, value) in [
        ("provider", expectation.provider.as_str()),
        ("product_name", expectation.product_name.as_str()),
        ("catalog_number", expectation.catalog_number.as_str()),
        ("accession_version", expectation.accession_version.as_str()),
    ] {
        if value.trim().is_empty() {
            errors.push(format!("'sequence_expectation.{field}' must be non-empty"));
        }
    }
    if expectation.expected_length_bp == 0 {
        errors.push("'sequence_expectation.expected_length_bp' must be positive".to_string());
    }
    if !matches!(
        expectation
            .expected_topology
            .trim()
            .to_ascii_lowercase()
            .as_str(),
        "linear" | "circular"
    ) {
        errors.push(
            "'sequence_expectation.expected_topology' must be 'linear' or 'circular'".to_string(),
        );
    }
    if let Some(catalog_accession) = catalog_accession
        && !catalog_accession
            .trim()
            .eq_ignore_ascii_case(expectation.accession_version.trim())
    {
        errors.push(format!(
            "'genbank_accession' '{}' must match sequence expectation accession_version '{}'",
            catalog_accession, expectation.accession_version
        ));
    }
    if expectation.required_features.is_empty() {
        errors.push("'sequence_expectation.required_features' must not be empty".to_string());
    }
    for feature in &expectation.required_features {
        if feature.id.trim().is_empty() {
            errors.push("sequence expectation feature id must be non-empty".to_string());
        }
        if feature.feature_kinds.is_empty() && feature.qualifier_terms.is_empty() {
            errors.push(format!(
                "sequence expectation feature '{}' needs feature_kinds or qualifier_terms",
                feature.id
            ));
        }
        if feature.expected_start_1based == Some(0) || feature.expected_end_1based == Some(0) {
            errors.push(format!(
                "sequence expectation feature '{}' coordinates are 1-based and must be positive",
                feature.id
            ));
        }
        if let (Some(start), Some(end)) =
            (feature.expected_start_1based, feature.expected_end_1based)
            && start > end
        {
            errors.push(format!(
                "sequence expectation feature '{}' start exceeds end",
                feature.id
            ));
        }
    }
    if expectation.provenance.is_empty() {
        errors.push("'sequence_expectation.provenance' must not be empty".to_string());
    }
}

#[derive(Debug, Clone)]
struct ResolvedCurrentEnsemblRemoteEntry {
    release: u32,
    sequence_remote: String,
    annotations_remote: String,
}

#[derive(Debug, Clone)]
struct ResolvedCurrentEnsemblCandidate {
    display_name: String,
    template: EnsemblCatalogTemplate,
    sequence_remote: String,
    annotations_remote: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EnsemblQuickInstallWriteMode {
    FullCatalog,
    OverlayEntry,
}

impl EnsemblQuickInstallWriteMode {
    fn label(self) -> &'static str {
        match self {
            Self::FullCatalog => "full_catalog",
            Self::OverlayEntry => "overlay_entry",
        }
    }
}

fn ensembl_template_metadata(entry: &GenomeCatalogEntry) -> Option<EnsemblCatalogTemplate> {
    entry
        .ensembl_template
        .as_ref()
        .and_then(normalize_ensembl_template)
}

fn normalize_ensembl_template(template: &EnsemblCatalogTemplate) -> Option<EnsemblCatalogTemplate> {
    let provider = template.provider.trim().to_ascii_lowercase();
    let collection = template.collection.trim().to_ascii_lowercase();
    let species_dir = template.species_dir.trim();
    let file_stem = template.file_stem.trim();
    if provider != "ensembl"
        || normalize_ensembl_collection(&collection).is_none()
        || species_dir.is_empty()
        || file_stem.is_empty()
        || template.release == 0
    {
        return None;
    }
    Some(EnsemblCatalogTemplate {
        provider,
        collection,
        species_dir: species_dir.to_string(),
        file_stem: file_stem.to_string(),
        release: template.release,
    })
}

fn normalize_ensembl_collection(collection: &str) -> Option<&'static str> {
    match collection.trim().to_ascii_lowercase().as_str() {
        "vertebrates" => Some("vertebrates"),
        "metazoa" => Some("metazoa"),
        _ => None,
    }
}

fn template_group_key(template: &EnsemblCatalogTemplate) -> String {
    format!(
        "{}:{}:{}",
        template.collection, template.species_dir, template.file_stem
    )
}

fn current_ensembl_collection_fasta_root_url(collection: &str) -> Option<&'static str> {
    match normalize_ensembl_collection(collection)? {
        "vertebrates" => Some("https://ftp.ensembl.org/pub/current/fasta/"),
        "metazoa" => Some("https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/current/fasta/"),
        _ => None,
    }
}

fn current_ensembl_collection_gtf_root_url(collection: &str) -> Option<&'static str> {
    match normalize_ensembl_collection(collection)? {
        "vertebrates" => Some("https://ftp.ensembl.org/pub/current/gtf/"),
        "metazoa" => Some("https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/current/gtf/"),
        _ => None,
    }
}

fn current_ensembl_fasta_listing_url(template: &EnsemblCatalogTemplate) -> String {
    match normalize_ensembl_collection(&template.collection).unwrap_or("vertebrates") {
        "vertebrates" => format!(
            "https://ftp.ensembl.org/pub/current/fasta/{}/dna/",
            template.species_dir
        ),
        "metazoa" => format!(
            "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/current/fasta/{}/dna/",
            template.species_dir
        ),
        _ => unreachable!(),
    }
}

fn current_ensembl_gtf_listing_url(template: &EnsemblCatalogTemplate) -> String {
    match normalize_ensembl_collection(&template.collection).unwrap_or("vertebrates") {
        "vertebrates" => format!(
            "https://ftp.ensembl.org/pub/current/gtf/{}/",
            template.species_dir
        ),
        "metazoa" => format!(
            "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/current/gtf/{}/",
            template.species_dir
        ),
        _ => unreachable!(),
    }
}

fn ensembl_release_fasta_url(
    template: &EnsemblCatalogTemplate,
    release: u32,
    filename: &str,
) -> String {
    match normalize_ensembl_collection(&template.collection).unwrap_or("vertebrates") {
        "vertebrates" => format!(
            "https://ftp.ensembl.org/pub/release-{release}/fasta/{}/dna/{}",
            template.species_dir, filename
        ),
        "metazoa" => format!(
            "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/release-{release}/fasta/{}/dna/{}",
            template.species_dir, filename
        ),
        _ => unreachable!(),
    }
}

fn ensembl_release_gtf_url(
    template: &EnsemblCatalogTemplate,
    release: u32,
    filename: &str,
) -> String {
    match normalize_ensembl_collection(&template.collection).unwrap_or("vertebrates") {
        "vertebrates" => format!(
            "https://ftp.ensembl.org/pub/release-{release}/gtf/{}/{}",
            template.species_dir, filename
        ),
        "metazoa" => format!(
            "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/release-{release}/gtf/{}/{}",
            template.species_dir, filename
        ),
        _ => unreachable!(),
    }
}

fn ensembl_collection_root_url(collection: &str) -> Option<&'static str> {
    match normalize_ensembl_collection(collection)? {
        "vertebrates" => Some("https://ftp.ensembl.org/pub/"),
        "metazoa" => Some("https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/"),
        _ => None,
    }
}

fn fetch_ensembl_collection_latest_release(
    collection: &str,
    fetch_text: &dyn Fn(&str) -> Result<String, String>,
) -> Result<u32, String> {
    let url = ensembl_collection_root_url(collection)
        .ok_or_else(|| format!("Unsupported Ensembl collection '{}'", collection))?;
    let listing = fetch_text(url)?;
    let pattern = if normalize_ensembl_collection(collection) == Some("vertebrates") {
        r"release-1[1-9][0-9]"
    } else {
        r"release-[0-9]+"
    };
    parse_latest_release_from_listing(&listing, pattern).ok_or_else(|| {
        format!(
            "Could not detect latest Ensembl release in listing '{}' using pattern '{}'",
            url, pattern
        )
    })
}

fn parse_latest_release_from_listing(listing: &str, pattern: &str) -> Option<u32> {
    let regex = Regex::new(pattern).ok()?;
    regex
        .find_iter(listing)
        .filter_map(|matched| matched.as_str().strip_prefix("release-"))
        .filter_map(|value| value.parse::<u32>().ok())
        .max()
}

fn parse_listing_href_values(listing: &str) -> Vec<String> {
    let href_regex = Regex::new(r#"href="([^"]+)""#).expect("valid href regex");
    let mut values: Vec<String> = href_regex
        .captures_iter(listing)
        .filter_map(|caps| caps.get(1).map(|m| m.as_str().trim().to_string()))
        .filter(|value| !value.is_empty() && !value.ends_with('/'))
        .collect();
    values.sort_unstable();
    values.dedup();
    values
}

fn parse_listing_directory_names(listing: &str) -> Vec<String> {
    let href_regex = Regex::new(r#"href="([^"]+)""#).expect("valid href regex");
    let mut values: Vec<String> = href_regex
        .captures_iter(listing)
        .filter_map(|caps| caps.get(1).map(|m| m.as_str().trim().to_string()))
        .filter(|value| value.ends_with('/'))
        .map(|value| value.trim_end_matches('/').to_string())
        .filter(|value| {
            !value.is_empty()
                && value != "."
                && value != ".."
                && !value.contains('?')
                && !value.contains('#')
        })
        .collect();
    values.sort_unstable();
    values.dedup();
    values
}

fn ensembl_species_display_name(species_dir: &str) -> String {
    species_dir
        .split('_')
        .filter(|token| !token.trim().is_empty())
        .map(|token| {
            let mut chars = token.chars();
            let Some(first) = chars.next() else {
                return String::new();
            };
            let mut out = String::new();
            out.extend(first.to_uppercase());
            out.push_str(&chars.as_str().to_ascii_lowercase());
            out
        })
        .collect::<Vec<_>>()
        .join(" ")
}

fn ensembl_installable_candidate_matches_filter(
    candidate: &EnsemblInstallableGenomeCandidate,
    filter: Option<&str>,
) -> bool {
    let tokens = filter
        .map(str::trim)
        .filter(|value| !value.is_empty())
        .map(|value| {
            value
                .split_whitespace()
                .map(|token| token.trim().to_ascii_lowercase())
                .filter(|token| !token.is_empty())
                .collect::<Vec<_>>()
        })
        .unwrap_or_default();
    if tokens.is_empty() {
        return true;
    }
    let haystack = format!(
        "{}\n{}\n{}",
        candidate.collection, candidate.species_dir, candidate.display_name
    )
    .to_ascii_lowercase();
    tokens.iter().all(|token| haystack.contains(token))
}

fn discover_ensembl_installable_genomes_with_fetcher(
    collection_filter: Option<&str>,
    filter: Option<&str>,
    fetch_text: &dyn Fn(&str) -> Result<String, String>,
) -> Result<EnsemblInstallableGenomeCatalog, String> {
    let requested_filter = collection_filter
        .map(str::trim)
        .filter(|value| !value.is_empty())
        .unwrap_or("all")
        .to_ascii_lowercase();
    let collections: Vec<&'static str> = match requested_filter.as_str() {
        "" | "all" => vec!["vertebrates", "metazoa"],
        other => vec![
            normalize_ensembl_collection(other)
                .ok_or_else(|| format!("Unsupported Ensembl collection '{}'", other))?,
        ],
    };
    let mut collection_latest_releases = HashMap::<String, u32>::new();
    let mut candidates = vec![];
    let mut warnings = vec![];

    for collection in collections {
        let fasta_root = current_ensembl_collection_fasta_root_url(collection)
            .ok_or_else(|| format!("Unsupported Ensembl collection '{}'", collection))?;
        let gtf_root = current_ensembl_collection_gtf_root_url(collection)
            .ok_or_else(|| format!("Unsupported Ensembl collection '{}'", collection))?;
        let latest_release = fetch_ensembl_collection_latest_release(collection, fetch_text)?;
        collection_latest_releases.insert(collection.to_string(), latest_release);

        let fasta_listing = fetch_text(fasta_root)?;
        let gtf_listing = fetch_text(gtf_root)?;
        let fasta_species = parse_listing_directory_names(&fasta_listing)
            .into_iter()
            .collect::<BTreeSet<_>>();
        let gtf_species = parse_listing_directory_names(&gtf_listing)
            .into_iter()
            .collect::<BTreeSet<_>>();
        if fasta_species.is_empty() || gtf_species.is_empty() {
            warnings.push(format!(
                "{}: current FASTA/GTF root listings were unexpectedly empty",
                collection
            ));
        }
        for species_dir in fasta_species.intersection(&gtf_species) {
            let candidate = EnsemblInstallableGenomeCandidate {
                collection: collection.to_string(),
                species_dir: species_dir.clone(),
                display_name: ensembl_species_display_name(species_dir),
                latest_release,
                current_fasta_listing_url: format!("{fasta_root}{species_dir}/dna/"),
                current_gtf_listing_url: format!("{gtf_root}{species_dir}/"),
            };
            if ensembl_installable_candidate_matches_filter(&candidate, filter) {
                candidates.push(candidate);
            }
        }
    }
    candidates.sort_by(|left, right| {
        left.collection
            .cmp(&right.collection)
            .then_with(|| left.display_name.cmp(&right.display_name))
            .then_with(|| left.species_dir.cmp(&right.species_dir))
    });
    warnings.sort_unstable();

    Ok(EnsemblInstallableGenomeCatalog {
        collection_filter: requested_filter,
        availability_basis: "current/fasta + current/gtf species-directory intersection"
            .to_string(),
        collection_latest_releases,
        candidates,
        warnings,
    })
}

fn extract_ensembl_fasta_stem(filename: &str) -> Option<String> {
    for suffix in [
        ".dna_sm.toplevel.fa.gz",
        ".dna.toplevel.fa.gz",
        ".dna_sm.primary_assembly.fa.gz",
        ".dna.primary_assembly.fa.gz",
    ] {
        if let Some(prefix) = filename.strip_suffix(suffix) {
            return Some(prefix.to_string());
        }
    }
    None
}

fn extract_ensembl_gtf_stem_and_release(filename: &str) -> Option<(String, u32)> {
    let regex = Regex::new(r#"^(.+)\.(\d+)\.gtf\.gz$"#).expect("valid Ensembl gtf stem regex");
    let captures = regex.captures(filename)?;
    let stem = captures.get(1)?.as_str().to_string();
    let release = captures.get(2)?.as_str().parse::<u32>().ok()?;
    Some((stem, release))
}

fn choose_current_ensembl_file_stem(
    fasta_listing: &str,
    gtf_listing: &str,
) -> Result<(String, String, String, u32), String> {
    let mut gtf_by_stem: HashMap<String, (String, u32)> = HashMap::new();
    for value in parse_listing_href_values(gtf_listing) {
        let Some((stem, release)) = extract_ensembl_gtf_stem_and_release(&value) else {
            continue;
        };
        match gtf_by_stem.get(&stem) {
            Some((_, best_release)) if *best_release >= release => {}
            _ => {
                gtf_by_stem.insert(stem, (value, release));
            }
        }
    }
    let mut fasta_candidates = parse_listing_href_values(fasta_listing)
        .into_iter()
        .filter_map(|value| {
            let stem = extract_ensembl_fasta_stem(&value)?;
            let (gtf_filename, release) = gtf_by_stem.get(&stem)?.clone();
            Some((value, stem, gtf_filename, release))
        })
        .collect::<Vec<_>>();
    fasta_candidates.sort_by(|left, right| {
        ensembl_fasta_filename_rank(&left.0)
            .cmp(&ensembl_fasta_filename_rank(&right.0))
            .then_with(|| left.1.cmp(&right.1))
    });
    fasta_candidates.into_iter().next().ok_or_else(|| {
        "Could not derive a matching Ensembl FASTA/GTF file stem from the current listings"
            .to_string()
    })
}

fn default_ensembl_quick_install_genome_id(
    display_name: &str,
    file_stem: &str,
    release: u32,
    collection: &str,
) -> String {
    let assembly = file_stem
        .split_once('.')
        .map(|(_, suffix)| suffix.to_string())
        .unwrap_or_else(|| file_stem.to_string());
    if normalize_ensembl_collection(collection) == Some("metazoa") {
        format!("{display_name} {assembly} Ensembl Metazoa {release}")
    } else {
        format!("{display_name} {assembly} Ensembl {release}")
    }
}

fn build_ensembl_quick_install_fragment_filename(
    template: &EnsemblCatalogTemplate,
    release: u32,
) -> String {
    let assembly = template
        .file_stem
        .split_once('.')
        .map(|(_, suffix)| suffix)
        .unwrap_or(template.file_stem.as_str());
    let assembly_slug = assembly
        .chars()
        .map(|ch| {
            if ch.is_ascii_alphanumeric() {
                ch.to_ascii_lowercase()
            } else {
                '_'
            }
        })
        .collect::<String>();
    format!(
        "ensembl_{}_{}_{}_{}.json",
        template.collection,
        template.species_dir,
        assembly_slug.trim_matches('_'),
        release
    )
}

fn preferred_overlay_catalog_dir(domain: CatalogDomain) -> Option<PathBuf> {
    if let Some(project_root) = configured_project_root() {
        return Some(
            project_root
                .join(".gentle")
                .join("catalogs")
                .join(domain.overlay_catalog_dir_name()),
        );
    }
    configured_user_config_root().map(|root| {
        root.join("catalogs")
            .join(domain.overlay_catalog_dir_name())
    })
}

fn resolve_ensembl_quick_install_output_path(
    catalog: &GenomeCatalog,
    output_catalog_path: Option<&str>,
    template: &EnsemblCatalogTemplate,
    domain: CatalogDomain,
) -> Result<PathBuf, String> {
    if let Some(requested) = output_catalog_path
        .map(str::trim)
        .filter(|value| !value.is_empty())
    {
        let requested_path = PathBuf::from(requested);
        if requested_path
            .extension()
            .and_then(|value| value.to_str())
            .map(|value| value.eq_ignore_ascii_case("json"))
            .unwrap_or(false)
        {
            return Ok(requested_path);
        }
        return Ok(
            requested_path.join(build_ensembl_quick_install_fragment_filename(
                template,
                template.release,
            )),
        );
    }
    if let Some(source_path) = catalog.catalog_path()
        && catalog.catalog_file_is_writable()
    {
        return Ok(source_path.to_path_buf());
    }
    if let Ok(origin_path) = fs::metadata(catalog.catalog_origin_label())
        && origin_path.is_dir()
    {
        return Ok(PathBuf::from(catalog.catalog_origin_label()).join(
            build_ensembl_quick_install_fragment_filename(template, template.release),
        ));
    }
    let Some(overlay_dir) = preferred_overlay_catalog_dir(domain) else {
        return Err(
            "Could not determine a writable overlay catalog location for Ensembl quick install"
                .to_string(),
        );
    };
    Ok(
        overlay_dir.join(build_ensembl_quick_install_fragment_filename(
            template,
            template.release,
        )),
    )
}

fn resolve_ensembl_quick_install_write_mode(
    catalog: &GenomeCatalog,
    output_catalog_path: Option<&str>,
    genome_id: &str,
    domain: CatalogDomain,
) -> Result<EnsemblQuickInstallWriteMode, String> {
    let _ = (genome_id, domain);
    if catalog.catalog_path().is_some() {
        if output_catalog_path
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .is_none()
        {
            if catalog.catalog_file_is_writable() {
                return Ok(EnsemblQuickInstallWriteMode::FullCatalog);
            }
            return Ok(EnsemblQuickInstallWriteMode::OverlayEntry);
        }
        return Ok(EnsemblQuickInstallWriteMode::FullCatalog);
    }
    Ok(EnsemblQuickInstallWriteMode::OverlayEntry)
}

fn load_catalog_entries_from_optional_file(
    path: &Path,
) -> Result<HashMap<String, GenomeCatalogEntry>, String> {
    if !path.exists() {
        return Ok(HashMap::new());
    }
    let text = fs::read_to_string(path)
        .map_err(|e| format!("Could not read genome catalog '{}': {e}", path.display()))?;
    serde_json::from_str::<HashMap<String, GenomeCatalogEntry>>(&text)
        .map_err(|e| format!("Could not parse genome catalog '{}': {e}", path.display()))
}

fn ensembl_quick_install_entry_matches_template(
    entry: &GenomeCatalogEntry,
    template: &EnsemblCatalogTemplate,
) -> bool {
    entry
        .ensembl_template
        .as_ref()
        .and_then(normalize_ensembl_template)
        .map(|existing| {
            existing.collection == template.collection
                && existing.species_dir == template.species_dir
                && existing.file_stem == template.file_stem
        })
        .unwrap_or(false)
}

fn validate_ensembl_quick_install_target(
    catalog: &GenomeCatalog,
    output_path: &Path,
    write_mode: EnsemblQuickInstallWriteMode,
    genome_id: &str,
    template: &EnsemblCatalogTemplate,
) -> Result<(), String> {
    match write_mode {
        EnsemblQuickInstallWriteMode::FullCatalog => {
            if let Some(existing) = catalog.entries.get(genome_id)
                && !ensembl_quick_install_entry_matches_template(existing, template)
            {
                return Err(format!(
                    "Genome id '{}' already exists in '{}' and points to a different catalog entry. Choose another genome id for this quick install.",
                    genome_id,
                    catalog.catalog_origin_label()
                ));
            }
        }
        EnsemblQuickInstallWriteMode::OverlayEntry => {
            let output_entries = load_catalog_entries_from_optional_file(output_path)?;
            if let Some(existing) = output_entries.get(genome_id) {
                if !ensembl_quick_install_entry_matches_template(existing, template) {
                    return Err(format!(
                        "Genome id '{}' already exists in overlay catalog '{}' and points to a different catalog entry. Choose another genome id for this quick install.",
                        genome_id,
                        output_path.display()
                    ));
                }
            } else if catalog.entries.contains_key(genome_id) {
                return Err(format!(
                    "Genome id '{}' already exists in the active catalog discovery. Writing a new overlay entry would create a duplicate id; choose another genome id.",
                    genome_id
                ));
            }
        }
    }
    Ok(())
}

fn build_ensembl_quick_install_catalog_entry(
    preview: &EnsemblQuickInstallPreview,
    domain: CatalogDomain,
) -> GenomeCatalogEntry {
    GenomeCatalogEntry {
        description: Some(preview.genome_id.clone()),
        summary: Some(format!(
            "Current Ensembl quick-install entry for {} ({})",
            preview.display_name, preview.species_dir
        )),
        sequence_remote: Some(preview.sequence_remote.clone()),
        annotations_remote: Some(preview.annotations_remote.clone()),
        cache_dir: default_cache_dir_for_domain(domain),
        aliases: vec![preview.species_dir.clone(), preview.display_name.clone()],
        search_terms: vec![
            preview.collection.clone(),
            preview.species_dir.clone(),
            preview.file_stem.clone(),
        ],
        species: Some(preview.display_name.clone()),
        ensembl_template: Some(EnsemblCatalogTemplate {
            provider: "ensembl".to_string(),
            collection: preview.collection.clone(),
            species_dir: preview.species_dir.clone(),
            file_stem: preview.file_stem.clone(),
            release: preview.release,
        }),
        ..GenomeCatalogEntry::default()
    }
}

fn resolve_current_ensembl_candidate(
    collection: &str,
    species_dir: &str,
    fetch_text: &dyn Fn(&str) -> Result<String, String>,
) -> Result<ResolvedCurrentEnsemblCandidate, String> {
    let normalized_collection = normalize_ensembl_collection(collection)
        .ok_or_else(|| format!("Unsupported Ensembl collection '{}'", collection))?;
    let trimmed_species_dir = species_dir.trim();
    if trimmed_species_dir.is_empty() {
        return Err("Ensembl quick install requires a non-empty species directory".to_string());
    }
    let fasta_listing_url = format!(
        "{}{}/dna/",
        current_ensembl_collection_fasta_root_url(normalized_collection)
            .ok_or_else(|| format!("Unsupported Ensembl collection '{}'", normalized_collection))?,
        trimmed_species_dir
    );
    let gtf_listing_url = format!(
        "{}{}/",
        current_ensembl_collection_gtf_root_url(normalized_collection)
            .ok_or_else(|| format!("Unsupported Ensembl collection '{}'", normalized_collection))?,
        trimmed_species_dir
    );
    let fasta_listing = fetch_text(&fasta_listing_url)?;
    let gtf_listing = fetch_text(&gtf_listing_url)?;
    let (fasta_filename, file_stem, gtf_filename, release) =
        choose_current_ensembl_file_stem(&fasta_listing, &gtf_listing)?;
    let template = EnsemblCatalogTemplate {
        provider: "ensembl".to_string(),
        collection: normalized_collection.to_string(),
        species_dir: trimmed_species_dir.to_string(),
        file_stem,
        release,
    };
    Ok(ResolvedCurrentEnsemblCandidate {
        display_name: ensembl_species_display_name(trimmed_species_dir),
        sequence_remote: ensembl_release_fasta_url(&template, release, &fasta_filename),
        annotations_remote: ensembl_release_gtf_url(&template, release, &gtf_filename),
        template,
    })
}

fn choose_current_ensembl_fasta_filename(listing: &str, file_stem: &str) -> Result<String, String> {
    let prefix = format!("{file_stem}.");
    let mut matches: Vec<String> = parse_listing_href_values(listing)
        .into_iter()
        .filter(|value| value.starts_with(&prefix) && value.ends_with(".fa.gz"))
        .collect();
    matches.sort_by_key(|value| ensembl_fasta_filename_rank(value));
    matches.into_iter().next().ok_or_else(|| {
        format!(
            "Could not locate FASTA file for Ensembl stem '{}'",
            file_stem
        )
    })
}

fn ensembl_fasta_filename_rank(filename: &str) -> usize {
    if filename.contains(".dna_sm.toplevel.fa.gz") {
        0
    } else if filename.contains(".dna.toplevel.fa.gz") {
        1
    } else if filename.contains(".dna_sm.primary_assembly.fa.gz") {
        2
    } else if filename.contains(".dna.primary_assembly.fa.gz") {
        3
    } else {
        4
    }
}

fn choose_current_ensembl_gtf_filename_and_release(
    listing: &str,
    file_stem: &str,
) -> Result<(String, u32), String> {
    let regex = Regex::new(&format!(
        r#"^{}\.(\d+)\.gtf\.gz$"#,
        regex::escape(file_stem)
    ))
    .map_err(|e| format!("Could not build Ensembl GTF matcher: {e}"))?;
    let mut best: Option<(String, u32)> = None;
    for value in parse_listing_href_values(listing) {
        let Some(caps) = regex.captures(&value) else {
            continue;
        };
        let Some(release) = caps.get(1).and_then(|m| m.as_str().parse::<u32>().ok()) else {
            continue;
        };
        match best.as_ref() {
            Some((_, best_release)) if *best_release >= release => {}
            _ => best = Some((value, release)),
        }
    }
    best.ok_or_else(|| format!("Could not locate GTF file for Ensembl stem '{}'", file_stem))
}

fn resolve_current_ensembl_remote_entry(
    template: &EnsemblCatalogTemplate,
    fetch_text: &dyn Fn(&str) -> Result<String, String>,
) -> Result<ResolvedCurrentEnsemblRemoteEntry, String> {
    let fasta_listing_url = current_ensembl_fasta_listing_url(template);
    let gtf_listing_url = current_ensembl_gtf_listing_url(template);
    let fasta_listing = fetch_text(&fasta_listing_url)?;
    let gtf_listing = fetch_text(&gtf_listing_url)?;
    let fasta_filename =
        choose_current_ensembl_fasta_filename(&fasta_listing, &template.file_stem)?;
    let (gtf_filename, release) =
        choose_current_ensembl_gtf_filename_and_release(&gtf_listing, &template.file_stem)?;
    Ok(ResolvedCurrentEnsemblRemoteEntry {
        release,
        sequence_remote: ensembl_release_fasta_url(template, release, &fasta_filename),
        annotations_remote: ensembl_release_gtf_url(template, release, &gtf_filename),
    })
}

fn rewrite_ensembl_catalog_key_release(
    genome_id: &str,
    template: &EnsemblCatalogTemplate,
    new_release: u32,
) -> Result<String, String> {
    let old_suffix = if normalize_ensembl_collection(&template.collection) == Some("metazoa") {
        format!("Ensembl Metazoa {}", template.release)
    } else {
        format!("Ensembl {}", template.release)
    };
    let new_suffix = if normalize_ensembl_collection(&template.collection) == Some("metazoa") {
        format!("Ensembl Metazoa {new_release}")
    } else {
        format!("Ensembl {new_release}")
    };
    if let Some(prefix) = genome_id.strip_suffix(&old_suffix) {
        return Ok(format!("{prefix}{new_suffix}"));
    }
    Err(format!(
        "Genome id '{}' does not end with expected Ensembl suffix '{}'",
        genome_id, old_suffix
    ))
}

fn build_updated_ensembl_catalog_entry(
    source_entry: &GenomeCatalogEntry,
    template: &EnsemblCatalogTemplate,
    release: u32,
    target_genome_id: &str,
    sequence_remote: &str,
    annotations_remote: &str,
) -> GenomeCatalogEntry {
    let mut next = source_entry.clone();
    next.annotation_release = None;
    next.description = Some(target_genome_id.to_string());
    next.sequence_remote = Some(sequence_remote.to_string());
    next.annotations_remote = Some(annotations_remote.to_string());
    next.ensembl_template = Some(EnsemblCatalogTemplate {
        provider: "ensembl".to_string(),
        collection: template.collection.clone(),
        species_dir: template.species_dir.clone(),
        file_stem: template.file_stem.clone(),
        release,
    });
    next
}

fn resolve_catalog_output_path(
    source_path: &Path,
    output_catalog_path: Option<&str>,
) -> Result<PathBuf, String> {
    match output_catalog_path
        .map(str::trim)
        .filter(|value| !value.is_empty())
    {
        Some(path) => Ok(PathBuf::from(path)),
        None => {
            if catalog_path_is_writable(source_path) {
                Ok(source_path.to_path_buf())
            } else {
                Err(format!(
                    "Genome catalog '{}' is not writable; save an updated catalog copy first",
                    source_path.display()
                ))
            }
        }
    }
}

fn catalog_path_is_writable(path: &Path) -> bool {
    if path.exists() {
        OpenOptions::new().append(true).open(path).is_ok()
    } else {
        path.parent()
            .map(|parent| {
                parent.exists()
                    && !parent
                        .metadata()
                        .map(|m| m.permissions().readonly())
                        .unwrap_or(true)
            })
            .unwrap_or(false)
    }
}

fn write_catalog_entries_to_path(
    output_path: &Path,
    entries: &HashMap<String, GenomeCatalogEntry>,
    require_writable_existing: bool,
    source_path: Option<&Path>,
) -> Result<(), String> {
    if require_writable_existing {
        let Some(source_path) = source_path else {
            return Err("Missing source catalog path for in-place catalog write".to_string());
        };
        if !catalog_path_is_writable(source_path) {
            return Err(format!(
                "Genome catalog '{}' is not writable; save an updated catalog copy first",
                source_path.display()
            ));
        }
    }
    validate_catalog_entries(output_path.to_string_lossy().as_ref(), entries)?;
    let mut sorted: std::collections::BTreeMap<String, GenomeCatalogEntry> =
        std::collections::BTreeMap::new();
    for (key, value) in entries {
        sorted.insert(key.clone(), value.clone());
    }
    let text = serde_json::to_string_pretty(&sorted).map_err(|e| {
        format!(
            "Could not serialize genome catalog '{}': {e}",
            output_path.display()
        )
    })?;
    if let Some(parent) = output_path.parent() {
        fs::create_dir_all(parent).map_err(|e| {
            format!(
                "Could not create catalog output directory '{}': {e}",
                parent.display()
            )
        })?;
    }
    fs::write(output_path, format!("{text}\n")).map_err(|e| {
        format!(
            "Could not write genome catalog '{}': {e}",
            output_path.display()
        )
    })
}

fn fetch_http_text_with_retry(source: &str) -> Result<String, String> {
    let response = fetch_http_source_with_retry(source)?;
    response
        .text()
        .map_err(|e| format!("Could not read HTTP response body from '{}': {e}", source))
}

fn infer_annotation_extension(source: &str) -> &'static str {
    let lower = source.to_ascii_lowercase();
    if lower.contains(".gbff")
        || lower.contains(".gbk")
        || lower.contains(".genbank")
        || lower.contains(".gb")
        || lower.contains("rettype=gbwithparts")
        || lower.contains("rettype=gb")
        || lower.contains("rettype=genbank")
    {
        "gbff"
    } else if lower.contains(".gff3") {
        "gff3"
    } else if lower.contains(".gff") {
        "gff"
    } else {
        "gtf"
    }
}

fn is_http_source(source: &str) -> bool {
    source.starts_with("http://") || source.starts_with("https://")
}

fn source_compare_key(source: &str) -> String {
    if is_http_source(source) {
        return source.trim().to_string();
    }
    let path = if let Some(stripped) = source.strip_prefix("file://") {
        PathBuf::from(stripped)
    } else {
        PathBuf::from(source)
    };
    fs::canonicalize(&path)
        .unwrap_or(path)
        .to_string_lossy()
        .to_string()
}

fn sources_equivalent(left: &str, right: &str) -> bool {
    source_compare_key(left) == source_compare_key(right)
}

fn is_gzip_source(source: &str) -> bool {
    source.to_ascii_lowercase().ends_with(".gz")
}

struct SourceReader {
    reader: Box<dyn Read>,
    total_bytes: Option<u64>,
}

fn open_source_reader(source: &str) -> Result<SourceReader, String> {
    if is_http_source(source) {
        let response = fetch_http_source_with_retry(source)?;
        let total_bytes = response.content_length();
        return Ok(SourceReader {
            reader: Box::new(response),
            total_bytes,
        });
    }
    let path = if let Some(stripped) = source.strip_prefix("file://") {
        PathBuf::from(stripped)
    } else {
        PathBuf::from(source)
    };
    let file = File::open(&path)
        .map_err(|e| format!("Could not open source file '{}': {e}", path.display()))?;
    let total_bytes = file.metadata().ok().map(|m| m.len());
    Ok(SourceReader {
        reader: Box::new(file),
        total_bytes,
    })
}

fn build_http_client() -> Result<reqwest::blocking::Client, String> {
    reqwest::blocking::Client::builder()
        .connect_timeout(Duration::from_secs(HTTP_CONNECT_TIMEOUT_SECS))
        .timeout(Duration::from_secs(HTTP_READ_TIMEOUT_SECS))
        .user_agent("gentle_rs/genome_prepare")
        .build()
        .map_err(|e| format!("Could not construct HTTP client: {e}"))
}

fn is_retryable_http_status(status: reqwest::StatusCode) -> bool {
    status.is_server_error() || status.as_u16() == 429 || status.as_u16() == 408
}

fn is_retryable_http_error(err: &reqwest::Error) -> bool {
    err.is_connect() || err.is_timeout() || err.is_request() || err.is_body()
}

fn fetch_http_source_with_retry(source: &str) -> Result<reqwest::blocking::Response, String> {
    let client = build_http_client()?;
    let source_hint = if source.to_ascii_lowercase().contains("ncbi.nlm.nih.gov") {
        " (NCBI source)"
    } else {
        ""
    };
    let mut last_error: Option<String> = None;
    for attempt in 1..=HTTP_RETRY_ATTEMPTS {
        match client.get(source).send() {
            Ok(response) => {
                let status = response.status();
                if status.is_success() {
                    return Ok(response);
                }
                let retryable = is_retryable_http_status(status);
                let msg = format!(
                    "HTTP {} for '{}' (attempt {}/{})",
                    status.as_u16(),
                    source,
                    attempt,
                    HTTP_RETRY_ATTEMPTS
                );
                last_error = Some(msg.clone());
                if retryable && attempt < HTTP_RETRY_ATTEMPTS {
                    let delay_ms = HTTP_RETRY_BASE_BACKOFF_MS.saturating_mul(1 << (attempt - 1));
                    thread::sleep(Duration::from_millis(delay_ms));
                    continue;
                }
                return Err(format!(
                    "Could not fetch '{}'{}: {}{}",
                    source,
                    source_hint,
                    msg,
                    if retryable {
                        " (retries exhausted)"
                    } else {
                        ""
                    }
                ));
            }
            Err(err) => {
                let retryable = is_retryable_http_error(&err);
                let msg = format!("{} (attempt {}/{})", err, attempt, HTTP_RETRY_ATTEMPTS);
                last_error = Some(msg.clone());
                if retryable && attempt < HTTP_RETRY_ATTEMPTS {
                    let delay_ms = HTTP_RETRY_BASE_BACKOFF_MS.saturating_mul(1 << (attempt - 1));
                    thread::sleep(Duration::from_millis(delay_ms));
                    continue;
                }
                return Err(format!(
                    "Could not fetch '{}'{}: {}{}",
                    source,
                    source_hint,
                    msg,
                    if retryable {
                        " (retries exhausted)"
                    } else {
                        ""
                    }
                ));
            }
        }
    }
    Err(format!(
        "Could not fetch '{}'{}: {}",
        source,
        source_hint,
        last_error.unwrap_or_else(|| "unknown error".to_string())
    ))
}

fn parse_content_range_header(value: &str) -> Option<(u64, Option<u64>)> {
    let rest = value.trim().strip_prefix("bytes ")?;
    let (range, total) = rest.split_once('/')?;
    let (start, _end) = range.split_once('-')?;
    let start = start.trim().parse::<u64>().ok()?;
    let total = {
        let trimmed = total.trim();
        if trimmed == "*" {
            None
        } else {
            Some(trimmed.parse::<u64>().ok()?)
        }
    };
    Some((start, total))
}

fn append_path_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut out: OsString = path.as_os_str().to_os_string();
    out.push(suffix);
    PathBuf::from(out)
}

fn download_http_source_with_resume<F>(
    source: &str,
    download_path: &Path,
    on_progress: &mut F,
) -> Result<Option<u64>, String>
where
    F: FnMut(u64, Option<u64>) -> bool,
{
    if let Some(parent) = download_path.parent() {
        fs::create_dir_all(parent).map_err(|e| {
            format!(
                "Could not create download directory '{}': {e}",
                parent.display()
            )
        })?;
    }
    let client = build_http_client()?;
    let source_hint = if source.to_ascii_lowercase().contains("ncbi.nlm.nih.gov") {
        " (NCBI source)"
    } else {
        ""
    };
    let mut resume_from = fs::metadata(download_path)
        .ok()
        .map(|m| m.len())
        .unwrap_or(0);
    let mut last_error: Option<String> = None;

    for attempt in 1..=HTTP_RETRY_ATTEMPTS {
        let mut request = client.get(source);
        if resume_from > 0 {
            request = request.header(reqwest::header::RANGE, format!("bytes={resume_from}-"));
        }
        let mut response = match request.send() {
            Ok(response) => response,
            Err(err) => {
                let retryable = is_retryable_http_error(&err);
                let msg = format!(
                    "request failed at offset {} (attempt {}/{}): {}",
                    resume_from, attempt, HTTP_RETRY_ATTEMPTS, err
                );
                last_error = Some(msg.clone());
                if retryable && attempt < HTTP_RETRY_ATTEMPTS {
                    let delay_ms = HTTP_RETRY_BASE_BACKOFF_MS.saturating_mul(1 << (attempt - 1));
                    thread::sleep(Duration::from_millis(delay_ms));
                    continue;
                }
                return Err(format!(
                    "Could not download '{}'{}: {}{}",
                    source,
                    source_hint,
                    msg,
                    if retryable {
                        " (retries exhausted)"
                    } else {
                        ""
                    }
                ));
            }
        };

        let status = response.status();
        if !(status.is_success() || status == reqwest::StatusCode::PARTIAL_CONTENT) {
            let retryable = is_retryable_http_status(status);
            let msg = format!(
                "HTTP {} at offset {} (attempt {}/{})",
                status.as_u16(),
                resume_from,
                attempt,
                HTTP_RETRY_ATTEMPTS
            );
            last_error = Some(msg.clone());
            if retryable && attempt < HTTP_RETRY_ATTEMPTS {
                let delay_ms = HTTP_RETRY_BASE_BACKOFF_MS.saturating_mul(1 << (attempt - 1));
                thread::sleep(Duration::from_millis(delay_ms));
                continue;
            }
            return Err(format!(
                "Could not download '{}'{}: {}{}",
                source,
                source_hint,
                msg,
                if retryable {
                    " (retries exhausted)"
                } else {
                    ""
                }
            ));
        }

        let mut append = resume_from > 0 && status == reqwest::StatusCode::PARTIAL_CONTENT;
        let mut base_done = if append { resume_from } else { 0 };
        let overall_total: Option<u64> = if append {
            let parsed_range = response
                .headers()
                .get(reqwest::header::CONTENT_RANGE)
                .and_then(|v| v.to_str().ok())
                .and_then(parse_content_range_header);
            if let Some((range_start, range_total)) = parsed_range {
                if range_start != resume_from {
                    // Server resumed from unexpected offset. Fall back to restart.
                    append = false;
                    base_done = 0;
                    response.content_length()
                } else {
                    range_total.or_else(|| {
                        response
                            .content_length()
                            .map(|v| range_start.saturating_add(v))
                    })
                }
            } else {
                response
                    .content_length()
                    .map(|v| base_done.saturating_add(v))
            }
        } else {
            response.content_length()
        };

        let mut writer = if append {
            OpenOptions::new()
                .create(true)
                .append(true)
                .open(download_path)
                .map_err(|e| {
                    format!(
                        "Could not open partial download '{}' for append: {e}",
                        download_path.display()
                    )
                })?
        } else {
            OpenOptions::new()
                .create(true)
                .truncate(true)
                .write(true)
                .open(download_path)
                .map_err(|e| {
                    format!(
                        "Could not create download file '{}': {e}",
                        download_path.display()
                    )
                })?
        };

        if !on_progress(base_done, overall_total) {
            return Err(prepare_cancelled_error("HTTP download progress"));
        }
        let mut transferred: u64 = 0;
        let mut copy_error: Option<String> = None;
        let mut buf = [0u8; 64 * 1024];
        loop {
            match response.read(&mut buf) {
                Ok(0) => break,
                Ok(n) => {
                    if let Err(e) = writer.write_all(&buf[..n]) {
                        copy_error = Some(format!(
                            "Could not write partial download '{}': {e}",
                            download_path.display()
                        ));
                        break;
                    }
                    transferred = transferred.saturating_add(n as u64);
                    if !on_progress(base_done.saturating_add(transferred), overall_total) {
                        return Err(prepare_cancelled_error("HTTP download progress"));
                    }
                }
                Err(e) => {
                    copy_error = Some(format!("Could not read HTTP response body: {e}"));
                    break;
                }
            }
        }
        if let Err(e) = writer.flush() {
            copy_error = Some(format!(
                "Could not flush partial download '{}': {e}",
                download_path.display()
            ));
        }
        let final_done = fs::metadata(download_path)
            .ok()
            .map(|m| m.len())
            .unwrap_or_else(|| base_done.saturating_add(transferred));

        if let Some(err) = copy_error {
            let msg = format!(
                "{} (offset {} attempt {}/{})",
                err, final_done, attempt, HTTP_RETRY_ATTEMPTS
            );
            last_error = Some(msg.clone());
            if attempt < HTTP_RETRY_ATTEMPTS {
                resume_from = final_done;
                let delay_ms = HTTP_RETRY_BASE_BACKOFF_MS.saturating_mul(1 << (attempt - 1));
                thread::sleep(Duration::from_millis(delay_ms));
                continue;
            }
            return Err(format!(
                "Could not download '{}'{}: {} (retries exhausted)",
                source, source_hint, msg
            ));
        }

        if let Some(total) = overall_total {
            if final_done < total {
                let msg = format!(
                    "incomplete download for '{}' (got {} of {} bytes at attempt {}/{})",
                    source, final_done, total, attempt, HTTP_RETRY_ATTEMPTS
                );
                last_error = Some(msg.clone());
                if attempt < HTTP_RETRY_ATTEMPTS {
                    resume_from = final_done;
                    let delay_ms = HTTP_RETRY_BASE_BACKOFF_MS.saturating_mul(1 << (attempt - 1));
                    thread::sleep(Duration::from_millis(delay_ms));
                    continue;
                }
                return Err(format!(
                    "Could not download '{}'{}: {} (retries exhausted)",
                    source, source_hint, msg
                ));
            }
            if final_done > total {
                let msg = format!(
                    "download size mismatch for '{}' (got {} bytes, expected {})",
                    source, final_done, total
                );
                last_error = Some(msg.clone());
                if attempt < HTTP_RETRY_ATTEMPTS {
                    resume_from = 0;
                    let delay_ms = HTTP_RETRY_BASE_BACKOFF_MS.saturating_mul(1 << (attempt - 1));
                    thread::sleep(Duration::from_millis(delay_ms));
                    continue;
                }
                return Err(format!(
                    "Could not download '{}'{}: {}",
                    source, source_hint, msg
                ));
            }
            if !on_progress(total, Some(total)) {
                return Err(prepare_cancelled_error("HTTP download completion"));
            }
            return Ok(Some(total));
        }

        if !on_progress(final_done, Some(final_done)) {
            return Err(prepare_cancelled_error("HTTP download completion"));
        }
        return Ok(Some(final_done));
    }

    Err(format!(
        "Could not download '{}'{}: {}",
        source,
        source_hint,
        last_error.unwrap_or_else(|| "unknown error".to_string())
    ))
}

struct ProgressReader<R, F> {
    inner: R,
    callback: F,
    bytes_done: u64,
}

impl<R, F> ProgressReader<R, F> {
    fn new(inner: R, callback: F) -> Self {
        Self {
            inner,
            callback,
            bytes_done: 0,
        }
    }
}

impl<R: Read, F: FnMut(u64) -> bool> Read for ProgressReader<R, F> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.bytes_done += n as u64;
        if !(self.callback)(self.bytes_done) {
            return Err(std::io::Error::new(
                std::io::ErrorKind::Interrupted,
                PREPARE_CANCELLED_BY_CALLER,
            ));
        }
        Ok(n)
    }
}

fn materialize_source_with_progress<F>(
    source: &str,
    destination: &Path,
    mut on_progress: F,
) -> Result<(), String>
where
    F: FnMut(u64, Option<u64>) -> bool,
{
    if let Some(parent) = destination.parent() {
        fs::create_dir_all(parent).map_err(|e| {
            format!(
                "Could not create destination directory '{}': {e}",
                parent.display()
            )
        })?;
    }
    let tmp_path = append_path_suffix(destination, ".part");

    if is_http_source(source) {
        if is_gzip_source(source) {
            let compressed_path = append_path_suffix(destination, ".download.part");
            let compressed_total =
                download_http_source_with_resume(source, &compressed_path, &mut on_progress)?;
            let compressed_size = compressed_total
                .or_else(|| fs::metadata(&compressed_path).ok().map(|m| m.len()))
                .unwrap_or(0);
            if !on_progress(compressed_size, compressed_total.or(Some(compressed_size))) {
                return Err(prepare_cancelled_error("annotation/sequence gzip download"));
            }
            let mut writer = BufWriter::new(
                File::create(&tmp_path)
                    .map_err(|e| format!("Could not create '{}': {e}", tmp_path.display()))?,
            );
            let mut decoder = MultiGzDecoder::new(BufReader::new(
                File::open(&compressed_path).map_err(|e| {
                    format!(
                        "Could not open downloaded gzip '{}' for decode: {e}",
                        compressed_path.display()
                    )
                })?,
            ));
            if let Err(e) = std::io::copy(&mut decoder, &mut writer)
                .map_err(|e| format!("Could not decompress '{source}': {e}"))
            {
                let _ = fs::remove_file(&tmp_path);
                return Err(e);
            }
            writer
                .flush()
                .map_err(|e| format!("Could not flush '{}': {e}", tmp_path.display()))?;
            fs::rename(&tmp_path, destination).map_err(|e| {
                format!(
                    "Could not finalize destination '{}': {e}",
                    destination.display()
                )
            })?;
            let _ = fs::remove_file(&compressed_path);
            return Ok(());
        }

        let downloaded_total =
            download_http_source_with_resume(source, &tmp_path, &mut on_progress)?;
        let done = downloaded_total
            .or_else(|| fs::metadata(&tmp_path).ok().map(|m| m.len()))
            .unwrap_or(0);
        if !on_progress(done, downloaded_total.or(Some(done))) {
            return Err(prepare_cancelled_error("annotation/sequence download"));
        }
        fs::rename(&tmp_path, destination).map_err(|e| {
            format!(
                "Could not finalize destination '{}': {e}",
                destination.display()
            )
        })?;
        return Ok(());
    }

    let SourceReader {
        reader,
        total_bytes,
    } = open_source_reader(source)?;
    if !on_progress(0, total_bytes) {
        return Err(prepare_cancelled_error("local source copy"));
    }
    let mut writer = BufWriter::new(
        File::create(&tmp_path)
            .map_err(|e| format!("Could not create '{}': {e}", tmp_path.display()))?,
    );

    let copy_result = if is_gzip_source(source) {
        let progress_reader = ProgressReader::new(reader, |done| on_progress(done, total_bytes));
        let mut decoder = MultiGzDecoder::new(progress_reader);
        std::io::copy(&mut decoder, &mut writer)
            .map_err(|e| format!("Could not decompress '{source}': {e}"))
    } else {
        let mut progress_reader =
            ProgressReader::new(reader, |done| on_progress(done, total_bytes));
        std::io::copy(&mut progress_reader, &mut writer)
            .map_err(|e| format!("Could not copy '{source}': {e}"))
    };

    if let Err(e) = copy_result {
        let _ = fs::remove_file(&tmp_path);
        return Err(e);
    }

    writer
        .flush()
        .map_err(|e| format!("Could not flush '{}': {e}", tmp_path.display()))?;
    let final_done = fs::metadata(&tmp_path).ok().map(|m| m.len()).unwrap_or(0);
    if !on_progress(total_bytes.unwrap_or(final_done), total_bytes) {
        return Err(prepare_cancelled_error("local source copy completion"));
    }
    fs::rename(&tmp_path, destination).map_err(|e| {
        format!(
            "Could not finalize destination '{}': {e}",
            destination.display()
        )
    })?;
    Ok(())
}

fn non_empty_regular_file_exists(path: &Path) -> bool {
    fs::metadata(path)
        .map(|meta| meta.is_file() && meta.len() > 0)
        .unwrap_or(false)
}

fn resolve_tool_executable(env_var: &str, default_bin: &str) -> String {
    crate::tool_overrides::resolve_tool_executable(env_var, default_bin)
}

fn resolve_executable_path(executable: &str) -> Option<String> {
    let trimmed = executable.trim();
    if trimmed.is_empty() {
        return None;
    }
    let candidate = Path::new(trimmed);
    if candidate.is_absolute() || candidate.components().count() > 1 {
        if candidate.exists() {
            return Some(canonical_or_display(candidate));
        }
        return None;
    }
    let path_env = std::env::var_os("PATH")?;
    for dir in std::env::split_paths(&path_env) {
        let joined = dir.join(trimmed);
        if joined.exists() {
            return Some(canonical_or_display(&joined));
        }
    }
    None
}

fn probe_external_binary(
    env_var: &str,
    tool_name: &str,
    executable: String,
    version_args: &[&str],
) -> ExternalBinaryPreflightProbe {
    let mut report = ExternalBinaryPreflightProbe {
        tool: tool_name.to_string(),
        env_var: env_var.to_string(),
        executable: executable.clone(),
        resolved_path: resolve_executable_path(&executable),
        ..ExternalBinaryPreflightProbe::default()
    };
    match Command::new(&executable).args(version_args).output() {
        Ok(output) => {
            report.found = true;
            report.status_code = output.status.code();
            report.version_probe_ok = output.status.success();
            let stdout = String::from_utf8_lossy(&output.stdout).to_string();
            let stderr = String::from_utf8_lossy(&output.stderr).to_string();
            let first_line = first_non_empty_output_line(&stdout, &stderr);
            if first_line != "no output" {
                report.version = Some(first_line.clone());
            }
            if !report.version_probe_ok {
                report.detail = Some(first_line);
            }
        }
        Err(err) if err.kind() == std::io::ErrorKind::NotFound => {
            report.found = false;
            report.error = Some(format!(
                "Executable '{}' was not found in PATH or configured path",
                executable
            ));
        }
        Err(err) => {
            report.found = report.resolved_path.is_some();
            report.error = Some(err.to_string());
        }
    }
    report
}

fn default_blast_db_prefix(install_dir: &Path) -> PathBuf {
    install_dir.join("blastdb").join("genome")
}

fn reset_genome_install_dir(install_dir: &Path) -> Result<(), String> {
    if !install_dir.exists() {
        return Ok(());
    }
    fs::remove_dir_all(install_dir).map_err(|e| {
        format!(
            "Could not remove stale genome install dir '{}': {e}",
            install_dir.display()
        )
    })
}

fn remove_optional_file(path: &Path, label: &str) -> Result<(), String> {
    if !path.exists() {
        return Ok(());
    }
    fs::remove_file(path)
        .map_err(|e| format!("Could not remove stale {label} '{}': {e}", path.display()))
}

fn reset_prepared_genome_index_artifacts(
    fasta_index_path: &Path,
    gene_index_path: &Path,
    transcript_index_path: Option<&Path>,
    blast_prefix_path: &Path,
) -> Result<(), String> {
    remove_optional_file(fasta_index_path, "FASTA index")?;
    remove_optional_file(gene_index_path, "gene index")?;
    if let Some(transcript_index_path) = transcript_index_path {
        remove_optional_file(transcript_index_path, "transcript index")?;
        invalidate_transcript_index_cache(transcript_index_path);
    }
    for blast_index_path in collect_blast_index_files(blast_prefix_path) {
        fs::remove_file(&blast_index_path).map_err(|e| {
            format!(
                "Could not remove stale BLAST index '{}': {e}",
                blast_index_path.display()
            )
        })?;
    }
    Ok(())
}

fn is_blast_index_suffix(suffix: &str) -> bool {
    let terminal_suffix = suffix.rsplit('.').next().unwrap_or(suffix);
    matches!(
        terminal_suffix,
        "nhr" | "nin" | "nsq" | "ndb" | "not" | "ntf" | "nto" | "nog" | "nos" | "nsd" | "nsi"
    )
}

fn collect_blast_index_files(db_prefix: &Path) -> Vec<PathBuf> {
    let Some(parent) = db_prefix.parent() else {
        return vec![];
    };
    let Some(base_name) = db_prefix.file_name().and_then(|v| v.to_str()) else {
        return vec![];
    };
    let prefix = format!("{base_name}.");
    let mut files: Vec<PathBuf> = fs::read_dir(parent)
        .ok()
        .into_iter()
        .flat_map(|iter| iter.flatten())
        .filter_map(|entry| {
            let name = entry.file_name();
            let name = name.to_str()?;
            if !name.starts_with(&prefix) {
                return None;
            }
            let suffix = name.strip_prefix(&prefix)?;
            if !is_blast_index_suffix(suffix) {
                return None;
            }
            Some(entry.path())
        })
        .collect();
    files.sort();
    files
}

fn is_blast_index_ready(index_files: &[PathBuf]) -> bool {
    let mut has_nhr = false;
    let mut has_nin = false;
    let mut has_nsq = false;
    let mut has_ndb = false;
    for path in index_files {
        let suffix = path
            .extension()
            .and_then(|v| v.to_str())
            .unwrap_or_default();
        match suffix {
            "nhr" => has_nhr = true,
            "nin" => has_nin = true,
            "nsq" => has_nsq = true,
            "ndb" => has_ndb = true,
            _ => {}
        }
    }
    (has_nhr && has_nin && has_nsq) || has_ndb
}

const BLAST_FINGERPRINT_FULL_FILE_MAX_BYTES: u64 = 16 * 1024 * 1024;
const BLAST_FINGERPRINT_SAMPLE_BYTES: usize = 1024 * 1024;
const BLAST_FINGERPRINT_ALGORITHM: &str = "sha256:index-file-full-or-edge-sampled-v1";

fn blast_index_file_identity(path: &Path) -> Result<String, String> {
    let metadata = fs::metadata(path)
        .map_err(|error| format!("Could not inspect '{}': {error}", path.display()))?;
    let size = metadata.len();
    let digest = if size <= BLAST_FINGERPRINT_FULL_FILE_MAX_BYTES {
        crate::digest_utils::sha256_file_hex(path)
            .map_err(|error| format!("Could not hash '{}': {error}", path.display()))?
    } else {
        let mut file = File::open(path)
            .map_err(|error| format!("Could not open '{}': {error}", path.display()))?;
        let sample_len = BLAST_FINGERPRINT_SAMPLE_BYTES.min(size as usize);
        let mut sampled = Vec::with_capacity(sample_len.saturating_mul(2).saturating_add(32));
        sampled.extend_from_slice(format!("size={size}\n").as_bytes());
        let mut head = vec![0u8; sample_len];
        file.read_exact(&mut head)
            .map_err(|error| format!("Could not sample '{}': {error}", path.display()))?;
        sampled.extend_from_slice(&head);
        let tail_start = size.saturating_sub(sample_len as u64);
        file.seek(SeekFrom::Start(tail_start))
            .map_err(|error| format!("Could not seek '{}': {error}", path.display()))?;
        let mut tail = vec![0u8; sample_len];
        file.read_exact(&mut tail)
            .map_err(|error| format!("Could not sample '{}': {error}", path.display()))?;
        sampled.extend_from_slice(&tail);
        crate::digest_utils::sha256_hex_bytes(&sampled)
    };
    let file_name = path
        .file_name()
        .and_then(|value| value.to_str())
        .unwrap_or_default();
    Ok(format!("{file_name}\t{size}\t{digest}"))
}

fn blast_index_content_fingerprint(index_files: &[PathBuf]) -> Result<String, String> {
    let mut identities = index_files
        .iter()
        .map(|path| blast_index_file_identity(path))
        .collect::<Result<Vec<_>, _>>()?;
    identities.sort();
    Ok(crate::digest_utils::sha256_prefixed_str(
        &identities.join("\n"),
    ))
}

fn first_decimal_u64(text: &str) -> Option<u64> {
    text.split_whitespace().find_map(|token| {
        let digits = token
            .chars()
            .filter(|ch| ch.is_ascii_digit())
            .collect::<String>();
        (!digits.is_empty())
            .then(|| digits.parse::<u64>().ok())
            .flatten()
    })
}

fn parse_blastdbcmd_info(text: &str) -> (Option<String>, Option<u64>, Option<u64>) {
    let mut database_version = None;
    let mut sequence_count = None;
    let mut total_bases = None;
    for line in text.lines() {
        let trimmed = line.trim();
        let lower = trimmed.to_ascii_lowercase();
        if lower.starts_with("blastdb version:") {
            database_version = trimmed
                .split_once(':')
                .map(|(_, value)| value.trim().to_string())
                .filter(|value| !value.is_empty());
        }
        if lower.contains("sequences") && lower.contains("total") {
            let mut parts = trimmed.split(';');
            sequence_count = parts.next().and_then(first_decimal_u64);
            total_bases = parts.next().and_then(first_decimal_u64);
        }
    }
    (database_version, sequence_count, total_bases)
}

fn blast_database_compatible_operations(kind: BlastDatabaseIndexKind) -> Vec<String> {
    match kind {
        BlastDatabaseIndexKind::GenomicDna => vec![
            "genomes blast".to_string(),
            "primers specificity".to_string(),
            "primers specificity-plan".to_string(),
            "primers transcript-assay-specificity-plan".to_string(),
        ],
        BlastDatabaseIndexKind::TranscriptomeCdna => vec![
            "genomes blast".to_string(),
            "primers specificity (whole-transcriptome cDNA)".to_string(),
            "primers specificity-plan".to_string(),
            "primers transcript-assay-specificity-plan".to_string(),
        ],
    }
}

fn inspect_blast_database_prefix(
    genome_id: &str,
    entry: &GenomeCatalogEntry,
    manifest: &GenomeInstallManifest,
    prefix: &Path,
) -> BlastDatabaseInspectionReport {
    inspect_blast_database_prefix_with_metadata(
        genome_id,
        entry,
        manifest.blast_index_kind,
        manifest.blast_masking.as_deref(),
        entry.reference_name.as_deref(),
        entry.reference_release.as_deref(),
        prefix,
    )
}

fn inspect_blast_database_resource_prefix(
    resource_id: &str,
    entry: &GenomeCatalogEntry,
    manifest: &BlastSequenceResourceManifest,
    prefix: &Path,
) -> BlastDatabaseInspectionReport {
    let mut report = inspect_blast_database_prefix_with_metadata(
        resource_id,
        entry,
        manifest.index_kind,
        Some(&manifest.masking),
        manifest.reference_name.as_deref(),
        manifest.reference_release.as_deref(),
        prefix,
    )
    .with_subject_annotations(manifest);
    if let Some(expected) = manifest.blast_content_fingerprint.as_deref()
        && report.content_fingerprint.as_deref() != Some(expected)
    {
        report.validation_status = "invalid".to_string();
        report.warnings.push(format!(
            "BLAST database content fingerprint does not match the resource manifest (expected '{}', observed '{}')",
            expected,
            report.content_fingerprint.as_deref().unwrap_or("missing")
        ));
    }
    if let Some(expected_algorithm) = manifest.blast_fingerprint_algorithm.as_deref()
        && expected_algorithm != report.fingerprint_algorithm
    {
        report.validation_status = "invalid".to_string();
        report.warnings.push(format!(
            "BLAST database fingerprint algorithm does not match the resource manifest (expected '{}', observed '{}')",
            expected_algorithm, report.fingerprint_algorithm
        ));
    }
    report
}

impl BlastDatabaseInspectionReport {
    fn with_subject_annotations(mut self, manifest: &BlastSequenceResourceManifest) -> Self {
        let Some(path) = manifest.subject_annotation_index_path.as_deref() else {
            self.subject_annotation_status = "unavailable".to_string();
            return self;
        };
        self.subject_annotation_index_path = Some(path.to_string());
        self.subject_annotation_fingerprint = manifest.subject_annotation_index_sha1.clone();
        self.subject_annotation_fingerprint_algorithm =
            Some(BLAST_SUBJECT_ANNOTATION_FINGERPRINT_ALGORITHM.to_string());
        if let Some(expected_sha1) = manifest.subject_annotation_index_sha1.as_deref() {
            match import_trace::measure_result(ImportPhase::AnnotationHash, || {
                compute_file_sha1(Path::new(path))
            }) {
                Ok(Some(observed_sha1)) if observed_sha1 == expected_sha1 => {}
                Ok(Some(_)) => {
                    self.subject_annotation_status = "stale".to_string();
                    self.warnings.push(
                        "Prepared BLAST subject annotation index fingerprint does not match its manifest"
                            .to_string(),
                    );
                    return self;
                }
                Ok(None) => {
                    self.subject_annotation_status = "unavailable".to_string();
                    self.warnings.push(format!(
                        "Prepared BLAST subject annotation index '{}' is missing",
                        path
                    ));
                    return self;
                }
                Err(error) => {
                    self.subject_annotation_status = "unavailable".to_string();
                    self.warnings.push(error);
                    return self;
                }
            }
        }
        match load_blast_subject_annotation_index(Path::new(path)) {
            Ok(index)
                if Some(index.sequence_sha1.as_str()) == manifest.sequence_sha1.as_deref() =>
            {
                self.subject_annotation_record_count = index.records.len();
                for record in index.records {
                    let source = record.annotation_source.as_str().to_string();
                    *self
                        .subject_annotation_source_counts
                        .entry(source)
                        .or_default() += 1;
                    if record.annotation_source != BlastSubjectAnnotationSource::Unavailable {
                        self.subject_annotation_annotated_count += 1;
                    }
                }
                self.subject_annotation_status = "ready".to_string();
            }
            Ok(_) => {
                self.subject_annotation_status = "stale".to_string();
                self.warnings.push(
                    "Prepared BLAST subject annotations do not match the current sequence checksum"
                        .to_string(),
                );
            }
            Err(error) => {
                self.subject_annotation_status = "unavailable".to_string();
                self.warnings.push(error);
            }
        }
        self
    }
}

#[allow(clippy::too_many_arguments)]
fn inspect_blast_database_prefix_with_metadata(
    genome_id: &str,
    entry: &GenomeCatalogEntry,
    index_kind: BlastDatabaseIndexKind,
    masking: Option<&str>,
    reference_name: Option<&str>,
    reference_release: Option<&str>,
    prefix: &Path,
) -> BlastDatabaseInspectionReport {
    let index_files = collect_blast_index_files(prefix);
    let index_files_present = is_blast_index_ready(&index_files);
    let executable = resolve_tool_executable(BLASTDBCMD_ENV_BIN, DEFAULT_BLASTDBCMD_BIN);
    let mut report = BlastDatabaseInspectionReport {
        schema: BLAST_DATABASE_INSPECTION_SCHEMA.to_string(),
        index_kind,
        source_genome_id: genome_id.to_string(),
        source_assembly: reference_name
            .map(str::to_string)
            .or_else(|| entry.reference_name.clone())
            .or_else(|| entry.ncbi_assembly_accession.clone())
            .or_else(|| entry.ncbi_assembly_name.clone())
            .or_else(|| Some(genome_id.to_string())),
        source_release: reference_release
            .map(str::to_string)
            .or_else(|| entry.reference_release.clone())
            .or_else(|| {
                entry
                    .ensembl_template
                    .as_ref()
                    .map(|template| format!("{} release {}", template.provider, template.release))
            }),
        masking: masking
            .map(str::to_string)
            .or_else(|| entry.blast_masking.clone())
            .unwrap_or_else(|| "not_recorded".to_string()),
        prefix: canonical_or_display(prefix),
        tool_executable: executable.clone(),
        fingerprint_algorithm: BLAST_FINGERPRINT_ALGORITHM.to_string(),
        subject_annotation_status: "unavailable".to_string(),
        index_files_present,
        compatible_operations: blast_database_compatible_operations(index_kind),
        ..BlastDatabaseInspectionReport::default()
    };
    if index_files_present {
        match blast_index_content_fingerprint(&index_files) {
            Ok(fingerprint) => report.content_fingerprint = Some(fingerprint),
            Err(error) => report.warnings.push(error),
        }
    } else {
        report
            .warnings
            .push("BLAST index files are incomplete or missing".to_string());
    }

    match Command::new(&executable).arg("-version").output() {
        Ok(output) => {
            let stdout = String::from_utf8_lossy(&output.stdout);
            let stderr = String::from_utf8_lossy(&output.stderr);
            let version = first_non_empty_output_line(&stdout, &stderr);
            if version != "no output" {
                report.tool_version = Some(version);
            }
        }
        Err(error) => report.warnings.push(format!(
            "Could not probe blastdbcmd version with '{}': {error}",
            executable
        )),
    }

    match Command::new(&executable)
        .args(["-db", &report.prefix, "-info"])
        .output()
    {
        Ok(output) => {
            report.blastdbcmd_reachable = true;
            report.status_code = output.status.code();
            let stdout = String::from_utf8_lossy(&output.stdout);
            let stderr = String::from_utf8_lossy(&output.stderr);
            let (database_version, sequence_count, total_bases) = parse_blastdbcmd_info(&stdout);
            report.blast_database_version = database_version;
            report.sequence_count = sequence_count;
            report.total_bases = total_bases;
            if !stderr.trim().is_empty() {
                report
                    .warnings
                    .push(format!("blastdbcmd stderr: {}", stderr.trim()));
            }
            report.validation_status = if output.status.success()
                && index_files_present
                && sequence_count.unwrap_or(0) > 0
                && total_bases.unwrap_or(0) > 0
                && report.content_fingerprint.is_some()
            {
                "valid".to_string()
            } else {
                "invalid".to_string()
            };
        }
        Err(error) => {
            report.validation_status = if index_files_present {
                "tool_unavailable".to_string()
            } else {
                "invalid".to_string()
            };
            report.warnings.push(format!(
                "Could not execute blastdbcmd '{}': {error}",
                executable
            ));
        }
    }
    report
}

fn first_non_empty_output_line(stdout: &str, stderr: &str) -> String {
    stdout
        .lines()
        .chain(stderr.lines())
        .find(|line| !line.trim().is_empty())
        .map(|line| line.trim().to_string())
        .unwrap_or_else(|| "no output".to_string())
}

fn wait_for_child_output_with_cancel(
    child: &mut Child,
    executable: &str,
    args: &[String],
    should_cancel: &mut dyn FnMut() -> bool,
) -> Result<Output, String> {
    let Some(stdout_pipe) = child.stdout.take() else {
        return Err(format!(
            "Could not capture blastn stdout for '{}' with args [{}]",
            executable,
            args.join(" ")
        ));
    };
    let Some(stderr_pipe) = child.stderr.take() else {
        return Err(format!(
            "Could not capture blastn stderr for '{}' with args [{}]",
            executable,
            args.join(" ")
        ));
    };

    let stdout_reader = thread::spawn(move || {
        let mut buf = Vec::new();
        let mut reader = BufReader::new(stdout_pipe);
        let _ = reader.read_to_end(&mut buf);
        buf
    });
    let stderr_reader = thread::spawn(move || {
        let mut buf = Vec::new();
        let mut reader = BufReader::new(stderr_pipe);
        let _ = reader.read_to_end(&mut buf);
        buf
    });

    loop {
        if should_cancel() {
            let _ = child.kill();
            let _ = child.wait();
            let _ = stdout_reader.join();
            let _ = stderr_reader.join();
            return Err(blast_cancelled_error("running blastn process"));
        }

        match child.try_wait() {
            Ok(Some(status)) => {
                let stdout = stdout_reader.join().unwrap_or_else(|_| vec![]);
                let stderr = stderr_reader.join().unwrap_or_else(|_| vec![]);
                return Ok(Output {
                    status,
                    stdout,
                    stderr,
                });
            }
            Ok(None) => {
                thread::sleep(Duration::from_millis(50));
            }
            Err(e) => {
                let _ = child.kill();
                let _ = child.wait();
                let _ = stdout_reader.join();
                let _ = stderr_reader.join();
                return Err(format!(
                    "Could not poll blastn process '{}' with args [{}]: {}",
                    executable,
                    args.join(" "),
                    e
                ));
            }
        }
    }
}

fn ensembl_stable_id_without_version(raw: &str, terminal_kind: u8) -> Option<&str> {
    let raw = raw.trim();
    let stable_id = match raw.rsplit_once('.') {
        Some((base, version))
            if !version.is_empty() && version.bytes().all(|byte| byte.is_ascii_digit()) =>
        {
            base
        }
        Some(_) => return None,
        None => raw,
    };
    if !stable_id.starts_with("ENS") {
        return None;
    }
    let digit_start = stable_id.bytes().position(|byte| byte.is_ascii_digit())?;
    let (prefix, numeric_id) = stable_id.split_at(digit_start);
    if !prefix.ends_with(terminal_kind as char)
        || !prefix.bytes().all(|byte| byte.is_ascii_uppercase())
        || numeric_id.is_empty()
        || !numeric_id.bytes().all(|byte| byte.is_ascii_digit())
    {
        return None;
    }
    Some(stable_id)
}

/// Return the normalized stable Ensembl transcript id for one strict subject id.
pub(crate) fn ensembl_transcript_stable_id(raw: &str) -> Option<&str> {
    ensembl_stable_id_without_version(raw, b'T')
}

/// Return a stable Ensembl gene ID only from a strict explicit identifier.
pub(crate) fn ensembl_gene_stable_id(raw: &str) -> Option<&str> {
    ensembl_stable_id_without_version(raw, b'G')
}

fn nonempty_blast_annotation_value(raw: Option<&str>) -> Option<String> {
    raw.map(str::trim)
        .filter(|value| !value.is_empty())
        .map(str::to_string)
}

fn parse_ensembl_fasta_subject_annotation(header: &str) -> BlastSubjectAnnotation {
    let header = header.trim();
    let record_id = header
        .split_whitespace()
        .next()
        .unwrap_or_default()
        .to_string();
    let Some(transcript_stable_id) = ensembl_transcript_stable_id(&record_id) else {
        return BlastSubjectAnnotation {
            record_id,
            annotation_source: BlastSubjectAnnotationSource::Unavailable,
            ..BlastSubjectAnnotation::default()
        };
    };
    let remainder = header
        .strip_prefix(record_id.as_str())
        .unwrap_or_default()
        .trim();
    let (metadata, description) = if let Some(description) = remainder.strip_prefix("description:")
    {
        ("", nonempty_blast_annotation_value(Some(description)))
    } else {
        match remainder.split_once(" description:") {
            Some((metadata, description)) => {
                (metadata, nonempty_blast_annotation_value(Some(description)))
            }
            None => (remainder, None),
        }
    };
    let mut fields = BTreeMap::<&str, &str>::new();
    for token in metadata.split_whitespace() {
        if matches!(token, "cdna" | "ncrna" | "dna" | "pep") {
            continue;
        }
        let Some((key, value)) = token.split_once(':') else {
            return BlastSubjectAnnotation {
                record_id,
                annotation_source: BlastSubjectAnnotationSource::Unavailable,
                ..BlastSubjectAnnotation::default()
            };
        };
        if key.is_empty() || value.is_empty() {
            return BlastSubjectAnnotation {
                record_id,
                annotation_source: BlastSubjectAnnotationSource::Unavailable,
                ..BlastSubjectAnnotation::default()
            };
        }
        fields.entry(key).or_insert(value);
    }
    let (gene_id, gene_stable_id) = match fields.get("gene").copied() {
        Some(gene_id) => {
            let Some(stable_id) = ensembl_gene_stable_id(gene_id) else {
                return BlastSubjectAnnotation {
                    record_id,
                    annotation_source: BlastSubjectAnnotationSource::Unavailable,
                    ..BlastSubjectAnnotation::default()
                };
            };
            (Some(gene_id.to_string()), Some(stable_id.to_string()))
        }
        None => (None, None),
    };
    BlastSubjectAnnotation {
        record_id: record_id.clone(),
        transcript_stable_id: Some(transcript_stable_id.to_string()),
        transcript_id: Some(record_id),
        gene_stable_id,
        gene_id,
        gene_symbol: nonempty_blast_annotation_value(fields.get("gene_symbol").copied()),
        gene_biotype: nonempty_blast_annotation_value(fields.get("gene_biotype").copied()),
        transcript_biotype: nonempty_blast_annotation_value(
            fields.get("transcript_biotype").copied(),
        ),
        description,
        db_xrefs: vec![],
        annotation_source: BlastSubjectAnnotationSource::EnsemblFastaDefline,
    }
}

fn parse_fasta_subject_annotations(path: &Path) -> Result<Vec<BlastSubjectAnnotation>, String> {
    let file = File::open(path).map_err(|error| {
        format!(
            "Could not open BLAST resource FASTA '{}' for subject annotations: {error}",
            path.display()
        )
    })?;
    let mut records = vec![];
    for line in BufReader::new(file).lines() {
        let line = line.map_err(|error| {
            format!(
                "Could not read BLAST resource FASTA '{}' for subject annotations: {error}",
                path.display()
            )
        })?;
        if let Some(header) = line.strip_prefix('>') {
            records.push(parse_ensembl_fasta_subject_annotation(header));
        }
    }
    Ok(records)
}

fn genbank_subject_annotation(seq: &gb_io::seq::Seq, record_idx: usize) -> BlastSubjectAnnotation {
    let record_id = genbank_record_chromosome(seq, record_idx);
    let mut gene_symbols = BTreeSet::new();
    let mut gene_biotypes = BTreeSet::new();
    let mut db_xrefs = BTreeSet::new();
    for feature in &seq.features {
        for (key, value) in &feature.qualifiers {
            let Some(value) = value
                .as_deref()
                .and_then(|value| nonempty_blast_annotation_value(Some(value)))
            else {
                continue;
            };
            match key.trim().to_ascii_lowercase().as_str() {
                "gene" => {
                    gene_symbols.insert(value);
                }
                "gene_biotype" | "gene_type" => {
                    gene_biotypes.insert(value);
                }
                "db_xref" | "dbxref" => {
                    db_xrefs.insert(value);
                }
                _ => {}
            }
        }
    }
    BlastSubjectAnnotation {
        record_id,
        gene_symbol: (gene_symbols.len() == 1)
            .then(|| gene_symbols.iter().next().cloned().unwrap_or_default()),
        gene_biotype: (gene_biotypes.len() == 1)
            .then(|| gene_biotypes.iter().next().cloned().unwrap_or_default()),
        description: nonempty_blast_annotation_value(seq.definition.as_deref()),
        db_xrefs: db_xrefs.into_iter().collect(),
        annotation_source: BlastSubjectAnnotationSource::GenbankRecord,
        ..BlastSubjectAnnotation::default()
    }
}

fn write_genbank_records_as_fasta(path: &Path, records: &[gb_io::seq::Seq]) -> Result<(), String> {
    let file = File::create(path).map_err(|error| {
        format!(
            "Could not convert GenBank BLAST resource '{}' to FASTA: {error}",
            path.display()
        )
    })?;
    let mut writer = BufWriter::new(file);
    for (record_idx, record) in records.iter().enumerate() {
        if record.seq.is_empty() {
            return Err(format!(
                "GenBank BLAST resource record '{}' has no sequence",
                genbank_record_chromosome(record, record_idx)
            ));
        }
        writeln!(writer, ">{}", genbank_record_chromosome(record, record_idx))
            .map_err(|error| format!("Could not write converted BLAST FASTA: {error}"))?;
        for chunk in record.seq.chunks(80) {
            writer
                .write_all(chunk)
                .and_then(|_| writer.write_all(b"\n"))
                .map_err(|error| format!("Could not write converted BLAST FASTA: {error}"))?;
        }
    }
    writer
        .flush()
        .map_err(|error| format!("Could not flush converted BLAST FASTA: {error}"))
}

fn normalize_genbank_blast_resource_if_needed(
    path: &Path,
) -> Result<Option<Vec<BlastSubjectAnnotation>>, String> {
    let mut prefix = [0u8; 64];
    let mut file = File::open(path).map_err(|error| {
        format!(
            "Could not inspect BLAST sequence resource '{}': {error}",
            path.display()
        )
    })?;
    let read = file.read(&mut prefix).map_err(|error| {
        format!(
            "Could not inspect BLAST sequence resource '{}': {error}",
            path.display()
        )
    })?;
    let starts_with_locus = String::from_utf8_lossy(&prefix[..read])
        .trim_start()
        .starts_with("LOCUS");
    drop(file);
    if !starts_with_locus {
        return Ok(None);
    }
    let records = gb_io::reader::parse_file(path.to_string_lossy().as_ref()).map_err(|error| {
        format!(
            "Could not parse GenBank BLAST sequence resource '{}': {error}",
            path.display()
        )
    })?;
    let annotations = records
        .iter()
        .enumerate()
        .map(|(record_idx, record)| genbank_subject_annotation(record, record_idx))
        .collect::<Vec<_>>();
    write_genbank_records_as_fasta(path, &records)?;
    Ok(Some(annotations))
}

fn load_blast_subject_annotation_index(path: &Path) -> Result<BlastSubjectAnnotationIndex, String> {
    let text =
        import_trace::measure_result(ImportPhase::AnnotationRead, || fs::read_to_string(path))
            .map_err(|error| {
                format!(
                    "Could not read BLAST subject annotation index '{}': {error}",
                    path.display()
                )
            })?;
    let decode_trace = import_trace::span(ImportPhase::AnnotationDecode);
    let decoded = serde_json::from_str::<BlastSubjectAnnotationIndex>(&text);
    decode_trace.finish(
        decoded.is_ok(),
        decoded.as_ref().ok().map(|index| index.records.len()),
    );
    let index = decoded.map_err(|error| {
        format!(
            "Could not parse BLAST subject annotation index '{}': {error}",
            path.display()
        )
    })?;
    if index.schema != BLAST_SUBJECT_ANNOTATION_INDEX_SCHEMA {
        return Err(format!(
            "Unsupported BLAST subject annotation index schema '{}' in '{}'; expected '{}'",
            index.schema,
            path.display(),
            BLAST_SUBJECT_ANNOTATION_INDEX_SCHEMA
        ));
    }
    Ok(index)
}

fn write_blast_subject_annotation_index(
    path: &Path,
    index: &BlastSubjectAnnotationIndex,
) -> Result<(), String> {
    let text = serde_json::to_string_pretty(index)
        .map_err(|error| format!("Could not serialize BLAST subject annotations: {error}"))?;
    fs::write(path, text).map_err(|error| {
        format!(
            "Could not write BLAST subject annotation index '{}': {error}",
            path.display()
        )
    })
}

fn write_blast_subject_annotation_index_from_fasta(
    resource_id: &str,
    sequence_path: &Path,
    sequence_sha1: &str,
    index_path: &Path,
) -> Result<String, String> {
    let mut records = parse_fasta_subject_annotations(sequence_path)?;
    records.sort_by(|left, right| left.record_id.cmp(&right.record_id));
    records.dedup_by(|left, right| left.record_id == right.record_id);
    let index = BlastSubjectAnnotationIndex {
        schema: BLAST_SUBJECT_ANNOTATION_INDEX_SCHEMA.to_string(),
        resource_id: resource_id.to_string(),
        sequence_sha1: sequence_sha1.to_string(),
        records,
    };
    write_blast_subject_annotation_index(index_path, &index)?;
    compute_file_sha1(index_path)?.ok_or_else(|| {
        format!(
            "Could not fingerprint BLAST subject annotation index '{}'",
            index_path.display()
        )
    })
}

fn fasta_accession_lengths(path: &Path) -> Result<BTreeMap<String, u64>, String> {
    let file = File::open(path)
        .map_err(|error| format!("Could not open FASTA '{}': {error}", path.display()))?;
    let mut rows = BTreeMap::new();
    let mut current_id: Option<String> = None;
    let mut current_length = 0u64;
    let finish_record = |rows: &mut BTreeMap<String, u64>,
                         record_id: Option<String>,
                         length: u64|
     -> Result<(), String> {
        let Some(record_id) = record_id else {
            return Ok(());
        };
        if rows.insert(record_id.clone(), length).is_some() {
            return Err(format!(
                "Prepared FASTA '{}' contains duplicate record id '{}'",
                path.display(),
                record_id
            ));
        }
        Ok(())
    };
    for line in BufReader::new(file).lines() {
        let line =
            line.map_err(|error| format!("Could not read FASTA '{}': {error}", path.display()))?;
        if let Some(header) = line.strip_prefix('>') {
            finish_record(&mut rows, current_id.take(), current_length)?;
            let record_id = header
                .split_whitespace()
                .next()
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .ok_or_else(|| {
                    format!("Prepared FASTA '{}' has an empty header", path.display())
                })?;
            current_id = Some(record_id.to_string());
            current_length = 0;
        } else {
            if current_id.is_none() && !line.trim().is_empty() {
                return Err(format!(
                    "Prepared sequence '{}' is not FASTA; adoption never converts source files",
                    path.display()
                ));
            }
            current_length = current_length.saturating_add(
                line.as_bytes()
                    .iter()
                    .filter(|byte| !byte.is_ascii_whitespace())
                    .count() as u64,
            );
        }
    }
    finish_record(&mut rows, current_id, current_length)?;
    if rows.is_empty() {
        return Err(format!(
            "Prepared FASTA '{}' contains no sequence records",
            path.display()
        ));
    }
    Ok(rows)
}

fn bounded_command_output(
    command: &mut Command,
    label: &str,
    timeout: Duration,
) -> Result<Output, String> {
    bounded_command_output_with_cancel(command, label, timeout, &mut || false)
}

fn bounded_command_output_with_cancel(
    command: &mut Command,
    label: &str,
    timeout: Duration,
    should_cancel: &mut dyn FnMut() -> bool,
) -> Result<Output, String> {
    // These calls capture version and accession/length metadata, not sequences.
    crate::supervised_process::run(
        command,
        label,
        crate::supervised_process::Limits {
            timeout,
            stdout_bytes: 512 * 1024 * 1024,
            stderr_bytes: 8 * 1024 * 1024,
            refuse_overflow: true,
        },
        None,
        should_cancel,
    )
    .map(|captured| captured.output)
}

fn blastdbcmd_accession_lengths(prefix: &Path) -> Result<BTreeMap<String, u64>, String> {
    let executable = resolve_tool_executable(BLASTDBCMD_ENV_BIN, DEFAULT_BLASTDBCMD_BIN);
    let mut command = Command::new(&executable);
    command.args([
        "-db",
        &canonical_or_display(prefix),
        "-entry",
        "all",
        "-outfmt",
        "%a %l",
    ]);
    let output = bounded_command_output(
        &mut command,
        "blastdbcmd accession/length verification",
        Duration::from_secs(300),
    )?;
    if !output.status.success() {
        return Err(format!(
            "blastdbcmd accession/length verification failed with status {:?}: {}",
            output.status.code(),
            String::from_utf8_lossy(&output.stderr).trim()
        ));
    }
    let stdout = String::from_utf8(output.stdout)
        .map_err(|error| format!("blastdbcmd accession/length output is not UTF-8: {error}"))?;
    let mut rows = BTreeMap::new();
    for (line_idx, line) in stdout.lines().enumerate() {
        let mut fields = line.split_whitespace();
        let record_id = fields.next().unwrap_or_default();
        let length = fields
            .next()
            .ok_or_else(|| {
                format!(
                    "blastdbcmd accession/length output line {} lacks a length",
                    line_idx.saturating_add(1)
                )
            })?
            .parse::<u64>()
            .map_err(|error| {
                format!(
                    "blastdbcmd accession/length output line {} has an invalid length: {error}",
                    line_idx.saturating_add(1)
                )
            })?;
        if record_id.is_empty() || fields.next().is_some() {
            return Err(format!(
                "blastdbcmd accession/length output line {} is malformed",
                line_idx.saturating_add(1)
            ));
        }
        if rows.insert(record_id.to_string(), length).is_some() {
            return Err(format!(
                "blastdbcmd returned duplicate accession '{}'",
                record_id
            ));
        }
    }
    if rows.is_empty() {
        return Err("blastdbcmd accession/length verification returned no records".to_string());
    }
    Ok(rows)
}

fn verify_blast_resource_accession_lengths(
    sequence_path: &Path,
    blast_db_prefix: &Path,
) -> Result<(), String> {
    let fasta_rows = fasta_accession_lengths(sequence_path)?;
    let database_rows = blastdbcmd_accession_lengths(blast_db_prefix)?;
    if fasta_rows == database_rows {
        return Ok(());
    }
    let fasta_only = fasta_rows
        .keys()
        .find(|record_id| !database_rows.contains_key(*record_id));
    let database_only = database_rows
        .keys()
        .find(|record_id| !fasta_rows.contains_key(*record_id));
    let length_mismatch = fasta_rows.iter().find_map(|(record_id, length)| {
        database_rows
            .get(record_id)
            .filter(|database_length| *database_length != length)
            .map(|database_length| (record_id, length, database_length))
    });
    Err(format!(
        "Prepared FASTA and BLAST database accession/length sets differ (fasta_records={}, database_records={}, fasta_only={}, database_only={}, length_mismatch={})",
        fasta_rows.len(),
        database_rows.len(),
        fasta_only.map(String::as_str).unwrap_or("none"),
        database_only.map(String::as_str).unwrap_or("none"),
        length_mismatch
            .map(|(record_id, fasta_length, database_length)| {
                format!("{record_id}:{fasta_length}!={database_length}")
            })
            .unwrap_or_else(|| "none".to_string())
    ))
}

fn ensure_blast_subject_annotation_index(
    resource_id: &str,
    sequence_path: &Path,
    index_path: &Path,
) -> Result<(String, String, bool), String> {
    let genbank_annotations = normalize_genbank_blast_resource_if_needed(sequence_path)?;
    let converted_from_genbank = genbank_annotations.is_some();
    let sequence_sha1 = compute_file_sha1(sequence_path)?.ok_or_else(|| {
        format!(
            "Could not fingerprint prepared BLAST sequence '{}'",
            sequence_path.display()
        )
    })?;
    if genbank_annotations.is_none()
        && index_path.exists()
        && let Ok(existing) = load_blast_subject_annotation_index(index_path)
        && existing.resource_id == resource_id
        && existing.sequence_sha1 == sequence_sha1
    {
        let index_sha1 = compute_file_sha1(index_path)?.ok_or_else(|| {
            format!(
                "Could not fingerprint BLAST subject annotation index '{}'",
                index_path.display()
            )
        })?;
        return Ok((sequence_sha1, index_sha1, false));
    }
    let mut records = match genbank_annotations {
        Some(records) => records,
        None => parse_fasta_subject_annotations(sequence_path)?,
    };
    records.sort_by(|left, right| left.record_id.cmp(&right.record_id));
    records.dedup_by(|left, right| left.record_id == right.record_id);
    let index = BlastSubjectAnnotationIndex {
        schema: BLAST_SUBJECT_ANNOTATION_INDEX_SCHEMA.to_string(),
        resource_id: resource_id.to_string(),
        sequence_sha1: sequence_sha1.clone(),
        records,
    };
    write_blast_subject_annotation_index(index_path, &index)?;
    let index_sha1 = compute_file_sha1(index_path)?.ok_or_else(|| {
        format!(
            "Could not fingerprint BLAST subject annotation index '{}'",
            index_path.display()
        )
    })?;
    Ok((sequence_sha1, index_sha1, converted_from_genbank))
}

fn ensure_blast_index(sequence_path: &Path, db_prefix: &Path) -> BlastIndexOutcome {
    let db_prefix_string = canonical_or_display(db_prefix);
    let mut outcome = BlastIndexOutcome {
        ready: false,
        executable: None,
        warnings: vec![],
    };

    let existing = collect_blast_index_files(db_prefix);
    if is_blast_index_ready(&existing) {
        outcome.ready = true;
        return outcome;
    }

    let executable = resolve_tool_executable(MAKEBLASTDB_ENV_BIN, DEFAULT_MAKEBLASTDB_BIN);
    outcome.executable = Some(executable.clone());

    if let Some(parent) = db_prefix.parent()
        && let Err(e) = fs::create_dir_all(parent)
    {
        outcome.warnings.push(format!(
            "BLAST indexing skipped for '{}': could not create directory '{}': {}",
            db_prefix_string,
            parent.display(),
            e
        ));
        return outcome;
    }

    let args = vec![
        "-in".to_string(),
        canonical_or_display(sequence_path),
        "-dbtype".to_string(),
        "nucl".to_string(),
        "-out".to_string(),
        db_prefix_string.clone(),
        "-parse_seqids".to_string(),
    ];
    match Command::new(&executable).args(&args).output() {
        Ok(output) => {
            let stdout = String::from_utf8_lossy(&output.stdout).to_string();
            let stderr = String::from_utf8_lossy(&output.stderr).to_string();
            if !output.status.success() {
                outcome.warnings.push(format!(
                    "BLAST indexing skipped for '{}': makeblastdb failed (status {:?}): {}",
                    db_prefix_string,
                    output.status.code(),
                    first_non_empty_output_line(&stdout, &stderr)
                ));
                return outcome;
            }
            let produced = collect_blast_index_files(db_prefix);
            if is_blast_index_ready(&produced) {
                outcome.ready = true;
            } else {
                outcome.warnings.push(format!(
                    "BLAST indexing skipped for '{}': makeblastdb reported success but index files were not produced",
                    db_prefix_string
                ));
            }
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            outcome.warnings.push(format!(
                "BLAST indexing skipped for '{}': makeblastdb executable '{}' not found (set {} to override)",
                db_prefix_string, executable, MAKEBLASTDB_ENV_BIN
            ));
        }
        Err(e) => {
            outcome.warnings.push(format!(
                "BLAST indexing skipped for '{}': could not run makeblastdb executable '{}': {}",
                db_prefix_string, executable, e
            ));
        }
    }
    outcome
}

fn normalize_blast_task(task: Option<&str>) -> Result<String, String> {
    let normalized = task
        .map(str::trim)
        .filter(|v| !v.is_empty())
        .unwrap_or("blastn-short")
        .to_ascii_lowercase();
    match normalized.as_str() {
        "blastn-short" | "blastn" => Ok(normalized),
        other => Err(format!(
            "Unsupported BLAST task '{}'. Expected one of: blastn-short, blastn",
            other
        )),
    }
}

fn normalize_blast_query_sequence(raw: &str) -> Result<String, String> {
    let normalized: String = raw
        .chars()
        .filter(|c| !c.is_ascii_whitespace())
        .map(|c| match c.to_ascii_uppercase() {
            'U' => 'T',
            other => other,
        })
        .collect();
    if normalized.is_empty() {
        return Err("BLAST query sequence is empty".to_string());
    }
    if normalized
        .chars()
        .any(|c| !c.is_ascii_alphabetic() && c != '*')
    {
        return Err(
            "BLAST query contains invalid characters; only nucleotide/IUPAC letters are supported"
                .to_string(),
        );
    }
    Ok(normalized)
}

pub(crate) fn parse_blastn_tabular_hits(stdout: &str) -> (Vec<BlastHit>, Vec<String>) {
    let mut hits: Vec<BlastHit> = vec![];
    let mut warnings: Vec<String> = vec![];
    for (idx, line) in stdout.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 13 || (cols.len() > 13 && cols.len() < 16) {
            if warnings.len() < 20 {
                warnings.push(format!(
                    "BLAST output line {} skipped: expected either 13 legacy or at least 16 aligned tab-separated fields, got {}",
                    idx + 1,
                    cols.len()
                ));
            }
            continue;
        }
        let parse_usize = |raw: &str, name: &str| -> Result<usize, String> {
            raw.parse::<usize>()
                .map_err(|e| format!("could not parse {name}='{raw}': {e}"))
        };
        let parse_f64 = |raw: &str, name: &str| -> Result<f64, String> {
            raw.parse::<f64>()
                .map_err(|e| format!("could not parse {name}='{raw}': {e}"))
        };
        let parsed: Result<BlastHit, String> = (|| {
            let (query_length, aligned_query, aligned_subject) = if cols.len() >= 16 {
                let query_length = parse_usize(cols[13], "qlen")?;
                if cols[14].is_empty() || cols[15].is_empty() {
                    return Err("aligned qseq/sseq must not be empty".to_string());
                }
                if cols[14].len() != cols[15].len() {
                    return Err(format!(
                        "aligned qseq/sseq lengths differ ({} versus {})",
                        cols[14].len(),
                        cols[15].len()
                    ));
                }
                (
                    Some(query_length),
                    Some(cols[14].to_ascii_uppercase()),
                    Some(cols[15].to_ascii_uppercase()),
                )
            } else {
                (None, None, None)
            };
            Ok(BlastHit {
                subject_id: cols[1].to_string(),
                identity_percent: parse_f64(cols[2], "pident")?,
                alignment_length: parse_usize(cols[3], "length")?,
                mismatches: parse_usize(cols[4], "mismatch")?,
                gap_opens: parse_usize(cols[5], "gapopen")?,
                query_start: parse_usize(cols[6], "qstart")?,
                query_end: parse_usize(cols[7], "qend")?,
                subject_start: parse_usize(cols[8], "sstart")?,
                subject_end: parse_usize(cols[9], "send")?,
                evalue: parse_f64(cols[10], "evalue")?,
                bit_score: parse_f64(cols[11], "bitscore")?,
                query_coverage_percent: cols[12].parse::<f64>().ok(),
                query_length,
                aligned_query,
                aligned_subject,
            })
        })();
        match parsed {
            Ok(hit) => hits.push(hit),
            Err(e) => {
                if warnings.len() < 20 {
                    warnings.push(format!("BLAST output line {} skipped: {}", idx + 1, e));
                }
            }
        }
    }
    (hits, warnings)
}

fn build_fasta_index_with_progress<F>(
    fasta_path: &Path,
    index_path: &Path,
    mut on_progress: F,
) -> Result<(), String>
where
    F: FnMut(u64, Option<u64>) -> bool,
{
    const PROGRESS_INTERVAL_BYTES: u64 = 8 * 1024 * 1024;
    let total_bytes = fs::metadata(fasta_path).ok().map(|m| m.len());
    let file = File::open(fasta_path)
        .map_err(|e| format!("Could not open FASTA '{}': {e}", fasta_path.display()))?;
    let mut reader = BufReader::new(file);
    let mut line = String::new();
    let mut byte_offset: u64 = 0;
    let mut next_progress_at = PROGRESS_INTERVAL_BYTES;
    let mut entries: Vec<(String, FastaIndexEntry, bool)> = Vec::new();
    // tuple fields: (name, entry, saw_short_line)
    let mut active: Option<(String, FastaIndexEntry, bool)> = None;
    if !on_progress(0, total_bytes) {
        return Err(prepare_cancelled_error("FASTA indexing start"));
    }

    loop {
        line.clear();
        let bytes_read = reader
            .read_line(&mut line)
            .map_err(|e| format!("Could not read FASTA '{}': {e}", fasta_path.display()))?;
        if bytes_read == 0 {
            break;
        }
        let stripped = line.trim_end_matches(&['\n', '\r'][..]);

        if stripped.starts_with('>') {
            if let Some((name, entry, _)) = active.take() {
                if entry.length == 0 {
                    return Err(format!(
                        "FASTA '{}' has empty sequence record '{}'",
                        fasta_path.display(),
                        name
                    ));
                }
                entries.push((name, entry, false));
            }
            let name = stripped
                .trim_start_matches('>')
                .split_whitespace()
                .next()
                .ok_or_else(|| {
                    format!("FASTA '{}' has malformed header line", fasta_path.display())
                })?
                .to_string();
            active = Some((
                name,
                FastaIndexEntry {
                    length: 0,
                    offset: 0,
                    line_bases: 0,
                    line_bytes: 0,
                },
                false,
            ));
        } else if !stripped.is_empty() {
            let seq_bases = stripped.len() as u64;
            if let Some((_, ref mut entry, ref mut saw_short_line)) = active {
                if entry.line_bases == 0 {
                    entry.offset = byte_offset;
                    entry.line_bases = seq_bases;
                    entry.line_bytes = bytes_read as u64;
                } else {
                    if seq_bases > entry.line_bases {
                        return Err(format!(
                            "FASTA '{}' has inconsistent line length; line longer than first line",
                            fasta_path.display()
                        ));
                    }
                    if *saw_short_line && seq_bases == entry.line_bases {
                        return Err(format!(
                            "FASTA '{}' has inconsistent line length after a short line",
                            fasta_path.display()
                        ));
                    }
                    if seq_bases < entry.line_bases {
                        *saw_short_line = true;
                    }
                }
                entry.length += seq_bases;
            } else {
                return Err(format!(
                    "FASTA '{}' contains sequence data before first header",
                    fasta_path.display()
                ));
            }
        }
        byte_offset += bytes_read as u64;
        if byte_offset >= next_progress_at {
            if !on_progress(byte_offset, total_bytes) {
                return Err(prepare_cancelled_error("FASTA indexing progress"));
            }
            next_progress_at = byte_offset.saturating_add(PROGRESS_INTERVAL_BYTES);
        }
    }

    if let Some((name, entry, _)) = active {
        if entry.length == 0 {
            return Err(format!(
                "FASTA '{}' has empty sequence record '{}'",
                fasta_path.display(),
                name
            ));
        }
        entries.push((name, entry, false));
    }
    if entries.is_empty() {
        return Err(format!(
            "FASTA '{}' does not contain any sequence records",
            fasta_path.display()
        ));
    }

    if let Some(parent) = index_path.parent() {
        fs::create_dir_all(parent).map_err(|e| {
            format!(
                "Could not create FASTA index directory '{}': {e}",
                parent.display()
            )
        })?;
    }
    let mut writer = BufWriter::new(File::create(index_path).map_err(|e| {
        format!(
            "Could not create FASTA index '{}': {e}",
            index_path.display()
        )
    })?);
    for (name, entry, _) in entries {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}",
            name, entry.length, entry.offset, entry.line_bases, entry.line_bytes
        )
        .map_err(|e| {
            format!(
                "Could not write FASTA index '{}': {e}",
                index_path.display()
            )
        })?;
    }
    writer.flush().map_err(|e| {
        format!(
            "Could not flush FASTA index '{}': {e}",
            index_path.display()
        )
    })?;
    if !on_progress(total_bytes.unwrap_or(byte_offset), total_bytes) {
        return Err(prepare_cancelled_error("FASTA indexing completion"));
    }
    Ok(())
}

/// Length-only view of the existing FAI parser for explicitly bound local consumers.
pub(crate) fn fasta_index_lengths(path: &Path) -> Result<BTreeMap<String, u64>, String> {
    load_fasta_index(path).map(|index| {
        index
            .into_iter()
            .map(|(name, entry)| (name, entry.length))
            .collect()
    })
}

/// Re-read one interval and return the manifest's actual FASTA source with it.
/// Only the caller's explicit source URLs are allowed; no catalog discovery,
/// compatible-genome fallback, chromosome aliases or preparation.
pub(crate) fn read_bound_prepared_interval(
    manifest_path: &Path,
    genome_id: &str,
    allowed_sources: &[&str],
    prepared_sha1: &str,
    chromosome: &str,
    start_1based: usize,
    end_1based: usize,
) -> Result<(String, String), String> {
    let manifest_meta = fs::metadata(manifest_path).map_err(|e| e.to_string())?;
    if !manifest_meta.is_file() || manifest_meta.len() > 1024 * 1024 {
        return Err("Expected a local preparation manifest up to 1 MiB".into());
    }
    let manifest = GenomeCatalog::load_manifest(manifest_path)?;
    if manifest.genome_id != genome_id
        || !allowed_sources.contains(&manifest.sequence_source.as_str())
        || manifest.sequence_sha1.as_deref() != Some(prepared_sha1)
    {
        return Err("Prepared genome key, source or checksum differs from the extraction".into());
    }
    // Never follow a project-supplied path into another installation.
    let manifest_path = manifest_path.canonicalize().map_err(|e| e.to_string())?;
    let local_file = |path: &str| -> Result<PathBuf, String> {
        let path = Path::new(path).canonicalize().map_err(|e| e.to_string())?;
        if path.parent() != manifest_path.parent() || !path.is_file() {
            return Err("Expected the FASTA and index beside the preparation manifest".into());
        }
        Ok(path)
    };
    let fasta = local_file(&manifest.sequence_path)?;
    let index = local_file(&manifest.fasta_index_path)?;
    if fs::metadata(&index).map_err(|e| e.to_string())?.len() > 32 * 1024 * 1024 {
        return Err("FASTA index exceeds 32 MiB".into());
    }
    let entries = load_fasta_index_checked(&index, true)?;
    let entry = entries
        .get(chromosome)
        .ok_or("Exact chromosome missing from prepared index")?;
    if start_1based == 0 || end_1based < start_1based || end_1based as u64 > entry.length {
        return Err("Interval outside the exact chromosome".into());
    }
    // A stale index must not redirect a valid chromosome key to another record.
    let mut file = File::open(&fasta).map_err(|e| e.to_string())?;
    let mut header = vec![0; entry.offset.min(8192) as usize];
    file.seek(SeekFrom::Start(entry.offset - header.len() as u64))
        .and_then(|_| file.read_exact(&mut header))
        .map_err(|e| e.to_string())?;
    let name = header
        .strip_suffix(b"\n")
        .and_then(|s| s.rsplit(|b| *b == b'\n').next())
        .and_then(|s| s.strip_prefix(b">"))
        .and_then(|s| s.split(|b| b.is_ascii_whitespace()).next());
    if name != Some(chromosome.as_bytes()) {
        return Err("Prepared FASTA header disagrees with its index".into());
    }
    let interval = read_fasta_slice(&fasta, entry, start_1based as u64, end_1based as u64)?;
    Ok((interval, manifest.sequence_source))
}

fn load_fasta_index(path: &Path) -> Result<HashMap<String, FastaIndexEntry>, String> {
    load_fasta_index_checked(path, false)
}

fn load_fasta_index_checked(
    path: &Path,
    require_unique: bool,
) -> Result<HashMap<String, FastaIndexEntry>, String> {
    let file = File::open(path)
        .map_err(|e| format!("Could not open FASTA index '{}': {e}", path.display()))?;
    let reader = BufReader::new(file);
    let mut map = HashMap::new();
    for (i, line) in reader.lines().enumerate() {
        let line =
            line.map_err(|e| format!("Could not read FASTA index '{}': {e}", path.display()))?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 5 {
            return Err(format!(
                "Invalid FASTA index line {} in '{}': expected 5 tab-separated fields",
                i + 1,
                path.display()
            ));
        }
        let name = cols[0].to_string();
        let length = cols[1].parse::<u64>().map_err(|e| {
            format!(
                "Invalid FASTA index length '{}' at line {} in '{}': {e}",
                cols[1],
                i + 1,
                path.display()
            )
        })?;
        let offset = cols[2].parse::<u64>().map_err(|e| {
            format!(
                "Invalid FASTA index offset '{}' at line {} in '{}': {e}",
                cols[2],
                i + 1,
                path.display()
            )
        })?;
        let line_bases = cols[3].parse::<u64>().map_err(|e| {
            format!(
                "Invalid FASTA index line_bases '{}' at line {} in '{}': {e}",
                cols[3],
                i + 1,
                path.display()
            )
        })?;
        let line_bytes = cols[4].parse::<u64>().map_err(|e| {
            format!(
                "Invalid FASTA index line_bytes '{}' at line {} in '{}': {e}",
                cols[4],
                i + 1,
                path.display()
            )
        })?;
        if line_bases == 0 || line_bytes == 0 {
            return Err(format!(
                "Invalid FASTA index line {} in '{}': line_bases/line_bytes must be > 0",
                i + 1,
                path.display()
            ));
        }
        if require_unique && map.contains_key(&name) {
            return Err(format!("Duplicate FASTA index entry '{name}'"));
        }
        map.insert(
            name,
            FastaIndexEntry {
                length,
                offset,
                line_bases,
                line_bytes,
            },
        );
    }
    if map.is_empty() {
        return Err(format!("FASTA index '{}' is empty", path.display()));
    }
    Ok(map)
}

fn read_fasta_slice(
    fasta_path: &Path,
    entry: &FastaIndexEntry,
    start_1based: u64,
    end_1based: u64,
) -> Result<String, String> {
    let start0 = start_1based - 1;
    let target_len = (end_1based - start_1based + 1) as usize;
    let row = start0 / entry.line_bases;
    let col = start0 % entry.line_bases;
    let seek_pos = entry
        .offset
        .checked_add(row.saturating_mul(entry.line_bytes))
        .and_then(|v| v.checked_add(col))
        .ok_or_else(|| "Computed FASTA seek position overflowed".to_string())?;

    let mut file = File::open(fasta_path)
        .map_err(|e| format!("Could not open FASTA '{}': {e}", fasta_path.display()))?;
    file.seek(SeekFrom::Start(seek_pos))
        .map_err(|e| format!("Could not seek FASTA '{}': {e}", fasta_path.display()))?;
    let mut reader = BufReader::new(file);

    let mut out: Vec<u8> = Vec::with_capacity(target_len);
    let mut chunk = [0u8; 8192];
    while out.len() < target_len {
        let n = reader
            .read(&mut chunk)
            .map_err(|e| format!("Could not read FASTA '{}': {e}", fasta_path.display()))?;
        if n == 0 {
            break;
        }
        for b in &chunk[..n] {
            if *b == b'\n' || *b == b'\r' {
                continue;
            }
            out.push(b.to_ascii_uppercase());
            if out.len() >= target_len {
                break;
            }
        }
    }
    if out.len() != target_len {
        return Err(format!(
            "Could not read requested interval from FASTA '{}'; expected {} bases, got {}",
            fasta_path.display(),
            target_len,
            out.len()
        ));
    }
    String::from_utf8(out).map_err(|e| format!("Extracted sequence is not valid UTF-8: {e}"))
}

fn build_gene_index_file<F>(
    annotation_path: &Path,
    gene_index_path: &Path,
    on_progress: F,
) -> Result<AnnotationParseReport, String>
where
    F: FnMut(u64, Option<u64>) -> bool,
{
    let (genes, report) =
        parse_annotation_gene_records_with_progress(annotation_path, on_progress)?;
    if let Some(parent) = gene_index_path.parent() {
        fs::create_dir_all(parent).map_err(|e| {
            format!(
                "Could not create gene-index directory '{}': {e}",
                parent.display()
            )
        })?;
    }
    let file = File::create(gene_index_path).map_err(|e| {
        format!(
            "Could not create gene-index file '{}': {e}",
            gene_index_path.display()
        )
    })?;
    let mut writer = BufWriter::new(file);
    serde_json::to_writer(&mut writer, &genes).map_err(|e| {
        format!(
            "Could not write gene index '{}': {e}",
            gene_index_path.display()
        )
    })?;
    writer.flush().map_err(|error| format!("Cannot flush gene index: {error}"))?;
    Ok(report)
}

pub(crate) struct GeneSetIndex {
    pub genes: Vec<GenomeGeneRecord>,
    pub context: gentle_protocol::BiologicalContext,
    pub evidence: gentle_protocol::gene_sets::GeneSetIndexEvidence,
    pub fallback_warning: Option<String>,
}

fn gene_index_digest(path: &Path) -> Result<String, String> {
    crate::digest_utils::sha256_file_hex(path)
        .map(|hex| format!("sha256:{hex}"))
        .map_err(|error| format!("Cannot fingerprint gene index '{}': {error}", path.display()))
}

fn load_gene_index_file(gene_index_path: &Path) -> Result<Vec<GenomeGeneRecord>, String> {
    let file = File::open(gene_index_path).map_err(|e| {
        format!(
            "Could not open gene index '{}': {e}",
            gene_index_path.display()
        )
    })?;
    serde_json::from_reader(BufReader::new(file)).map_err(|e| {
        format!(
            "Could not parse gene index '{}': {e}",
            gene_index_path.display()
        )
    })
}

fn transcript_index_cache() -> &'static Mutex<HashMap<String, Arc<Vec<GenomeTranscriptRecord>>>> {
    static CACHE: OnceLock<Mutex<HashMap<String, Arc<Vec<GenomeTranscriptRecord>>>>> =
        OnceLock::new();
    CACHE.get_or_init(|| Mutex::new(HashMap::new()))
}

fn invalidate_transcript_index_cache(path: &Path) {
    let key = canonical_or_display(path);
    if let Ok(mut cache) = transcript_index_cache().lock() {
        cache.remove(&key);
    }
}

fn build_transcript_index_file<F>(
    annotation_path: &Path,
    transcript_index_path: &Path,
    on_progress: F,
) -> Result<(), String>
where
    F: FnMut(u64, Option<u64>) -> bool,
{
    let transcripts =
        parse_tabular_annotation_transcript_records_with_progress(annotation_path, on_progress)?;
    if let Some(parent) = transcript_index_path.parent() {
        fs::create_dir_all(parent).map_err(|e| {
            format!(
                "Could not create transcript-index directory '{}': {e}",
                parent.display()
            )
        })?;
    }
    let file = File::create(transcript_index_path).map_err(|e| {
        format!(
            "Could not create transcript index '{}': {e}",
            transcript_index_path.display()
        )
    })?;
    serde_json::to_writer(BufWriter::new(file), &transcripts).map_err(|e| {
        format!(
            "Could not write transcript index '{}': {e}",
            transcript_index_path.display()
        )
    })?;
    invalidate_transcript_index_cache(transcript_index_path);
    Ok(())
}

fn load_transcript_index_file(
    transcript_index_path: &Path,
) -> Result<Vec<GenomeTranscriptRecord>, String> {
    let file = File::open(transcript_index_path).map_err(|e| {
        format!(
            "Could not open transcript index '{}': {e}",
            transcript_index_path.display()
        )
    })?;
    serde_json::from_reader(BufReader::new(file)).map_err(|e| {
        format!(
            "Could not parse transcript index '{}': {e}",
            transcript_index_path.display()
        )
    })
}

fn load_transcript_index_file_cached(
    transcript_index_path: &Path,
) -> Result<Arc<Vec<GenomeTranscriptRecord>>, String> {
    let key = canonical_or_display(transcript_index_path);
    if let Ok(cache) = transcript_index_cache().lock()
        && let Some(records) = cache.get(&key)
    {
        return Ok(Arc::clone(records));
    }
    let records = Arc::new(load_transcript_index_file(transcript_index_path)?);
    if let Ok(mut cache) = transcript_index_cache().lock() {
        cache.insert(key, Arc::clone(&records));
    }
    Ok(records)
}

fn parse_tabular_annotation_transcript_records_with_progress<F>(
    path: &Path,
    mut on_progress: F,
) -> Result<Vec<GenomeTranscriptRecord>, String>
where
    F: FnMut(u64, Option<u64>) -> bool,
{
    const PROGRESS_INTERVAL_BYTES: u64 = 8 * 1024 * 1024;
    let total_bytes = fs::metadata(path).ok().map(|m| m.len());
    let file = File::open(path)
        .map_err(|e| format!("Could not open annotation file '{}': {e}", path.display()))?;
    let mut reader = BufReader::new(file);
    let mut transcripts: HashMap<String, TranscriptAccum> = HashMap::new();
    let mut bytes_read_total: u64 = 0;
    let mut next_progress_at = PROGRESS_INTERVAL_BYTES;
    let mut raw_line: Vec<u8> = vec![];
    if !on_progress(0, total_bytes) {
        return Err(prepare_cancelled_error("transcript index start"));
    }
    loop {
        raw_line.clear();
        let line_bytes = reader
            .read_until(b'\n', &mut raw_line)
            .map_err(|e| format!("Could not read annotation file '{}': {e}", path.display()))?;
        if line_bytes == 0 {
            break;
        }
        bytes_read_total = bytes_read_total.saturating_add(line_bytes as u64);
        if bytes_read_total >= next_progress_at {
            if !on_progress(bytes_read_total, total_bytes) {
                return Err(prepare_cancelled_error("transcript index progress"));
            }
            next_progress_at = bytes_read_total.saturating_add(PROGRESS_INTERVAL_BYTES);
        }
        if raw_line.ends_with(b"\n") {
            raw_line.pop();
        }
        if raw_line.ends_with(b"\r") {
            raw_line.pop();
        }
        let Ok(line) = std::str::from_utf8(&raw_line) else {
            continue;
        };
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 9 {
            continue;
        }
        let chromosome = cols[0].trim();
        if chromosome.is_empty() {
            continue;
        }
        let feature_kind = cols[2].trim().to_ascii_lowercase();
        if !matches!(
            feature_kind.as_str(),
            "transcript" | "mrna" | "exon" | "cds"
        ) {
            continue;
        }
        let Some(row_start) = parse_annotation_coordinate(cols[3]) else {
            continue;
        };
        let Some(row_end) = parse_annotation_coordinate(cols[4]) else {
            continue;
        };
        if row_start == 0 || row_end < row_start {
            continue;
        }
        let attrs = parse_annotation_attributes(cols[8]);
        let is_transcript_row = feature_kind == "transcript" || feature_kind == "mrna";
        let row_gene_id = pick_transcript_gene_id(&attrs, is_transcript_row);
        let row_gene_name = pick_transcript_gene_name(&attrs);
        let transcript_group_id = if is_transcript_row {
            pick_annotation_attribute(&attrs, &["id", "transcript_id", "transcript", "name"])
        } else {
            pick_annotation_attribute(&attrs, &["parent", "transcript_id", "transcript"])
        }
        .map(|value| normalize_transcript_id(&value))
        .filter(|value| !value.is_empty())
        .or_else(|| {
            is_transcript_row.then(|| {
                format!(
                    "{}:{}-{}",
                    row_gene_id
                        .as_deref()
                        .or(row_gene_name.as_deref())
                        .unwrap_or("transcript"),
                    row_start,
                    row_end
                )
            })
        });
        let Some(transcript_group_id) = transcript_group_id else {
            continue;
        };
        let accession_keys: &[&str] = if is_transcript_row {
            &["transcript_id", "transcript", "name", "id"]
        } else {
            // Name/ID on an exon or CDS identifies that child, not its transcript.
            &["transcript_id", "transcript"]
        };
        let transcript_id = pick_annotation_attribute(&attrs, accession_keys)
            .map(|value| normalize_transcript_id(&value))
            .filter(|value| !value.is_empty());
        let strand = cols[6].chars().next().and_then(|c| match c {
            '+' | '-' => Some(c),
            _ => None,
        });
        // GFF3 transcript IDs are relationship identifiers, while
        // transcript_id/Name carry the public accession. NCBI may align the
        // same accession to multiple genomic sequences, so neither accession
        // nor relationship ID is globally unique without the sequence name.
        let mut attach_to_transcript = |group_id: &str| {
            let transcript_key = format!("{chromosome}\u{1f}{group_id}");
            let transcript_id = transcript_id.as_deref().unwrap_or(group_id);
            let entry = transcripts
                .entry(transcript_key)
                .or_insert_with(|| TranscriptAccum {
                    chromosome: chromosome.to_string(),
                    transcript_id: transcript_id.to_string(),
                    gene_id: row_gene_id.clone(),
                    gene_name: row_gene_name.clone(),
                    strand,
                    transcript_start_1based: None,
                    transcript_end_1based: None,
                    exons_1based: vec![],
                    cds_1based: vec![],
                });
            // Prefer the transcript's own metadata regardless of whether its
            // children appeared first and supplied a less specific fallback.
            if entry.gene_id.is_none() || (is_transcript_row && row_gene_id.is_some()) {
                entry.gene_id = row_gene_id.clone();
            }
            if entry.gene_name.is_none() || (is_transcript_row && row_gene_name.is_some()) {
                entry.gene_name = row_gene_name.clone();
            }
            if entry.strand.is_none() {
                entry.strand = strand;
            }
            if is_transcript_row {
                entry.transcript_id = transcript_id.to_string();
                entry.transcript_start_1based = Some(row_start);
                entry.transcript_end_1based = Some(row_end);
            } else if feature_kind == "exon" {
                entry.exons_1based.push((row_start, row_end));
            } else {
                entry.cds_1based.push((row_start, row_end));
            }
        };
        if !is_transcript_row
            && attrs
                .get("parent")
                .is_some_and(|value| !value.trim().is_empty())
        {
            for parent in transcript_group_id
                .split(',')
                .map(str::trim)
                .filter(|parent| !parent.is_empty())
            {
                attach_to_transcript(parent);
            }
        } else {
            attach_to_transcript(&transcript_group_id);
        }
    }
    if !on_progress(total_bytes.unwrap_or(bytes_read_total), total_bytes) {
        return Err(prepare_cancelled_error("transcript index completion"));
    }
    Ok(finalize_transcript_records(
        transcripts.into_values().collect(),
    ))
}

fn finalize_transcript_records(accums: Vec<TranscriptAccum>) -> Vec<GenomeTranscriptRecord> {
    let mut out: Vec<GenomeTranscriptRecord> = accums
        .into_iter()
        .filter_map(|mut tx| {
            tx.exons_1based
                .sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
            tx.exons_1based.dedup();
            tx.cds_1based
                .sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
            tx.cds_1based.dedup();

            let transcript_start = tx
                .transcript_start_1based
                .or_else(|| tx.exons_1based.first().map(|(start, _)| *start))?;
            let transcript_end = tx
                .transcript_end_1based
                .or_else(|| tx.exons_1based.last().map(|(_, end)| *end))?;
            if transcript_end < transcript_start {
                return None;
            }
            if tx.exons_1based.is_empty() {
                tx.exons_1based.push((transcript_start, transcript_end));
            }
            Some(GenomeTranscriptRecord {
                chromosome: tx.chromosome,
                transcript_id: tx.transcript_id,
                gene_id: tx.gene_id,
                gene_name: tx.gene_name,
                strand: tx.strand,
                transcript_start_1based: transcript_start,
                transcript_end_1based: transcript_end,
                exons_1based: tx.exons_1based,
                cds_1based: tx.cds_1based,
            })
        })
        .collect();
    out.sort_by(|a, b| {
        a.chromosome
            .cmp(&b.chromosome)
            .then(a.transcript_start_1based.cmp(&b.transcript_start_1based))
            .then(a.transcript_end_1based.cmp(&b.transcript_end_1based))
            .then(a.transcript_id.cmp(&b.transcript_id))
    });
    out
}

fn filter_transcript_records_for_interval(
    transcripts: &[GenomeTranscriptRecord],
    chromosome: &str,
    start_1based: usize,
    end_1based: usize,
    gene_id_hint: Option<&str>,
    gene_name_hint: Option<&str>,
) -> Vec<GenomeTranscriptRecord> {
    let gene_id_hint_norm = gene_id_hint
        .map(normalize_gene_match_token)
        .filter(|v| !v.is_empty());
    let gene_name_hint_norm = gene_name_hint
        .map(normalize_gene_match_token)
        .filter(|v| !v.is_empty());

    let mut out: Vec<GenomeTranscriptRecord> = transcripts
        .iter()
        .filter(|record| chromosome_names_match(chromosome, &record.chromosome))
        .filter(|record| {
            record.transcript_end_1based >= start_1based
                && record.transcript_start_1based <= end_1based
        })
        .filter(|record| {
            let matches_gene_id = gene_id_hint_norm
                .as_ref()
                .map(|hint| {
                    record
                        .gene_id
                        .as_deref()
                        .map(|value| normalize_gene_match_token(value) == *hint)
                        .unwrap_or(false)
                })
                .unwrap_or(false);
            let matches_gene_name = gene_name_hint_norm
                .as_ref()
                .map(|hint| {
                    record
                        .gene_name
                        .as_deref()
                        .map(|value| normalize_gene_match_token(value) == *hint)
                        .unwrap_or(false)
                })
                .unwrap_or(false);
            if gene_id_hint_norm.is_none() && gene_name_hint_norm.is_none() {
                true
            } else {
                matches_gene_id || matches_gene_name
            }
        })
        .filter_map(|record| {
            let clipped_start = record.transcript_start_1based.max(start_1based);
            let clipped_end = record.transcript_end_1based.min(end_1based);
            if clipped_end < clipped_start {
                return None;
            }
            let mut clipped_exons: Vec<(usize, usize)> = record
                .exons_1based
                .iter()
                .filter_map(|(start, end)| {
                    let clipped_start = (*start).max(start_1based);
                    let clipped_end = (*end).min(end_1based);
                    (clipped_end >= clipped_start).then_some((clipped_start, clipped_end))
                })
                .collect();
            clipped_exons.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
            clipped_exons.dedup();
            let mut clipped_cds: Vec<(usize, usize)> = record
                .cds_1based
                .iter()
                .filter_map(|(start, end)| {
                    let clipped_start = (*start).max(start_1based);
                    let clipped_end = (*end).min(end_1based);
                    (clipped_end >= clipped_start).then_some((clipped_start, clipped_end))
                })
                .collect();
            clipped_cds.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
            clipped_cds.dedup();
            if clipped_exons.is_empty() {
                clipped_exons.push((clipped_start, clipped_end));
            }
            Some(GenomeTranscriptRecord {
                chromosome: record.chromosome.clone(),
                transcript_id: record.transcript_id.clone(),
                gene_id: record.gene_id.clone(),
                gene_name: record.gene_name.clone(),
                strand: record.strand,
                transcript_start_1based: clipped_start,
                transcript_end_1based: clipped_end,
                exons_1based: clipped_exons,
                cds_1based: clipped_cds,
            })
        })
        .collect();
    out.sort_by(|a, b| a.transcript_id.cmp(&b.transcript_id));
    out
}

fn parse_annotation_gene_records_with_progress<F>(
    path: &Path,
    on_progress: F,
) -> Result<(Vec<GenomeGeneRecord>, AnnotationParseReport), String>
where
    F: FnMut(u64, Option<u64>) -> bool,
{
    if is_genbank_annotation_path(path) {
        parse_genbank_gene_records_with_progress(path, on_progress)
    } else if is_xml_annotation_path(path) {
        parse_ncbi_xml_gene_records_with_progress(path, on_progress)
    } else {
        parse_tabular_annotation_gene_records_with_progress(path, on_progress)
    }
}

fn validate_transcript_index_annotation_format(
    genome_id: &str,
    annotation_path: &Path,
) -> Result<(), EngineError> {
    let format = if is_genbank_annotation_path(annotation_path) {
        "GenBank"
    } else if is_xml_annotation_path(annotation_path) {
        "XML"
    } else {
        return Ok(());
    };
    Err(EngineError::new(
        ErrorCode::Unsupported,
        format!(
            "Prepared transcript index unsupported for {format} annotation '{}' (genome '{genome_id}'). \
             Use a compatible GTF/GFF annotation for prepared-genome transcript indexing, or inspect \
             transcript features imported into a project sequence. This is unavailable annotation \
             coverage, not evidence of zero transcripts.",
            annotation_path.display()
        ),
    ))
}

fn is_genbank_annotation_path(path: &Path) -> bool {
    let lower = path
        .file_name()
        .and_then(|v| v.to_str())
        .unwrap_or_default()
        .to_ascii_lowercase();
    lower.ends_with(".gb")
        || lower.ends_with(".gbk")
        || lower.ends_with(".gbff")
        || lower.ends_with(".genbank")
}

fn is_xml_annotation_path(path: &Path) -> bool {
    path.file_name()
        .and_then(|v| v.to_str())
        .map(|name| name.to_ascii_lowercase().ends_with(".xml"))
        .unwrap_or(false)
}

fn parse_tabular_annotation_gene_records_with_progress<F>(
    path: &Path,
    mut on_progress: F,
) -> Result<(Vec<GenomeGeneRecord>, AnnotationParseReport), String>
where
    F: FnMut(u64, Option<u64>) -> bool,
{
    const PROGRESS_INTERVAL_BYTES: u64 = 8 * 1024 * 1024;
    let total_bytes = fs::metadata(path).ok().map(|m| m.len());
    let file = File::open(path)
        .map_err(|e| format!("Could not open annotation file '{}': {e}", path.display()))?;
    let mut reader = BufReader::new(file);
    let mut genes: Vec<GenomeGeneRecord> = vec![];
    let mut total_lines: usize = 0;
    let mut skipped_lines: usize = 0;
    let mut malformed_lines: usize = 0;
    let mut issue_examples: Vec<AnnotationParseIssue> = vec![];
    let mut bytes_read_total: u64 = 0;
    let mut next_progress_at = PROGRESS_INTERVAL_BYTES;
    let mut raw_line: Vec<u8> = vec![];
    if !on_progress(0, total_bytes) {
        return Err(prepare_cancelled_error("annotation parse start"));
    }
    loop {
        raw_line.clear();
        let line_bytes = reader
            .read_until(b'\n', &mut raw_line)
            .map_err(|e| format!("Could not read annotation file '{}': {e}", path.display()))?;
        if line_bytes == 0 {
            break;
        }
        total_lines = total_lines.saturating_add(1);
        bytes_read_total = bytes_read_total.saturating_add(line_bytes as u64);
        if bytes_read_total >= next_progress_at {
            if !on_progress(bytes_read_total, total_bytes) {
                return Err(prepare_cancelled_error("annotation parse progress"));
            }
            next_progress_at = bytes_read_total.saturating_add(PROGRESS_INTERVAL_BYTES);
        }
        if raw_line.ends_with(b"\n") {
            raw_line.pop();
        }
        if raw_line.ends_with(b"\r") {
            raw_line.pop();
        }
        let line = match std::str::from_utf8(&raw_line) {
            Ok(v) => v.to_string(),
            Err(_) => {
                malformed_lines = malformed_lines.saturating_add(1);
                skipped_lines = skipped_lines.saturating_add(1);
                push_annotation_parse_issue(
                    &mut issue_examples,
                    total_lines,
                    "line is not valid UTF-8",
                    &String::from_utf8_lossy(&raw_line),
                );
                continue;
            }
        };
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            skipped_lines = skipped_lines.saturating_add(1);
            continue;
        }

        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 9 {
            malformed_lines = malformed_lines.saturating_add(1);
            skipped_lines = skipped_lines.saturating_add(1);
            push_annotation_parse_issue(
                &mut issue_examples,
                total_lines,
                "expected at least 9 tab-separated columns",
                trimmed,
            );
            continue;
        }

        let chromosome = cols[0].trim();
        if chromosome.is_empty() {
            malformed_lines = malformed_lines.saturating_add(1);
            skipped_lines = skipped_lines.saturating_add(1);
            push_annotation_parse_issue(
                &mut issue_examples,
                total_lines,
                "chromosome/contig column is empty",
                trimmed,
            );
            continue;
        }

        let feature_kind = cols[2];
        let start_1based = match parse_annotation_coordinate(cols[3]) {
            Some(v) => v,
            None => {
                malformed_lines = malformed_lines.saturating_add(1);
                skipped_lines = skipped_lines.saturating_add(1);
                push_annotation_parse_issue(
                    &mut issue_examples,
                    total_lines,
                    "invalid start coordinate",
                    trimmed,
                );
                continue;
            }
        };
        let end_1based = match parse_annotation_coordinate(cols[4]) {
            Some(v) => v,
            None => {
                malformed_lines = malformed_lines.saturating_add(1);
                skipped_lines = skipped_lines.saturating_add(1);
                push_annotation_parse_issue(
                    &mut issue_examples,
                    total_lines,
                    "invalid end coordinate",
                    trimmed,
                );
                continue;
            }
        };
        let strand_raw = cols[6];
        let attrs_raw = cols[8];

        if !is_gene_feature_kind(feature_kind) {
            skipped_lines = skipped_lines.saturating_add(1);
            continue;
        }
        if start_1based == 0 || end_1based < start_1based {
            malformed_lines = malformed_lines.saturating_add(1);
            skipped_lines = skipped_lines.saturating_add(1);
            push_annotation_parse_issue(
                &mut issue_examples,
                total_lines,
                "gene interval has start/end inconsistency",
                trimmed,
            );
            continue;
        }
        let attrs = parse_annotation_attributes(attrs_raw);
        let gene_name = pick_gene_name(&attrs);
        let mut gene_id = pick_gene_id(&attrs);
        let biotype = pick_gene_biotype(&attrs);
        if gene_name.is_none() && gene_id.is_none() {
            gene_id = Some(format!("{}_{}_{}", chromosome, start_1based, end_1based));
        }
        let strand = strand_raw.chars().next().and_then(|c| match c {
            '+' | '-' => Some(c),
            _ => None,
        });
        genes.push(GenomeGeneRecord {
            chromosome: chromosome.to_string(),
            start_1based,
            end_1based,
            strand,
            gene_id,
            gene_name,
            biotype,
        });
    }
    genes.sort_by(|a, b| {
        let a_name = a
            .gene_name
            .as_deref()
            .or(a.gene_id.as_deref())
            .unwrap_or(&a.chromosome);
        let b_name = b
            .gene_name
            .as_deref()
            .or(b.gene_id.as_deref())
            .unwrap_or(&b.chromosome);
        a_name
            .cmp(b_name)
            .then(a.chromosome.cmp(&b.chromosome))
            .then(a.start_1based.cmp(&b.start_1based))
            .then(a.end_1based.cmp(&b.end_1based))
    });
    if !on_progress(total_bytes.unwrap_or(bytes_read_total), total_bytes) {
        return Err(prepare_cancelled_error("annotation parse completion"));
    }
    let issue_examples_len = issue_examples.len();
    let report = AnnotationParseReport {
        path: canonical_or_display(path),
        source_format: "tabular".to_string(),
        total_lines,
        parsed_gene_records: genes.len(),
        skipped_lines,
        malformed_lines,
        issue_examples,
        truncated_issue_count: malformed_lines.saturating_sub(issue_examples_len),
    };
    Ok((genes, report))
}

fn parse_genbank_gene_records_with_progress<F>(
    path: &Path,
    mut on_progress: F,
) -> Result<(Vec<GenomeGeneRecord>, AnnotationParseReport), String>
where
    F: FnMut(u64, Option<u64>) -> bool,
{
    let total_bytes = fs::metadata(path).ok().map(|m| m.len());
    if !on_progress(0, total_bytes) {
        return Err(prepare_cancelled_error("GenBank annotation parse start"));
    }
    let parsed = gb_io::reader::parse_file(path.to_string_lossy().as_ref()).map_err(|e| {
        format!(
            "Could not parse GenBank annotation file '{}': {e}",
            path.display()
        )
    })?;
    let records = collect_genbank_like_gene_records(&parsed);
    let total_done = total_bytes.unwrap_or(0);
    if !on_progress(total_done, total_bytes) {
        return Err(prepare_cancelled_error(
            "GenBank annotation parse completion",
        ));
    }
    let report = AnnotationParseReport {
        path: canonical_or_display(path),
        source_format: "genbank".to_string(),
        total_lines: 0,
        parsed_gene_records: records.len(),
        skipped_lines: 0,
        malformed_lines: 0,
        issue_examples: vec![],
        truncated_issue_count: 0,
    };
    Ok((records, report))
}

fn parse_ncbi_xml_gene_records_with_progress<F>(
    path: &Path,
    mut on_progress: F,
) -> Result<(Vec<GenomeGeneRecord>, AnnotationParseReport), String>
where
    F: FnMut(u64, Option<u64>) -> bool,
{
    let total_bytes = fs::metadata(path).ok().map(|m| m.len());
    if !on_progress(0, total_bytes) {
        return Err(prepare_cancelled_error("XML annotation parse start"));
    }
    let (parsed, dialect) = parse_gbseq_xml_file_with_dialect(path.to_string_lossy().as_ref())
        .map_err(|e| {
            format!(
                "Could not parse XML annotation file '{}': {e}",
                path.display()
            )
        })?;
    let records = collect_genbank_like_gene_records(&parsed);
    let total_done = total_bytes.unwrap_or(0);
    if !on_progress(total_done, total_bytes) {
        return Err(prepare_cancelled_error("XML annotation parse completion"));
    }
    let report = AnnotationParseReport {
        path: canonical_or_display(path),
        source_format: match dialect {
            NcbiXmlDialect::GbSetGbSeq => "xml_gbseq",
            NcbiXmlDialect::InsdSetInsdSeq => "xml_insdseq",
            NcbiXmlDialect::Unknown => "xml",
        }
        .to_string(),
        total_lines: 0,
        parsed_gene_records: records.len(),
        skipped_lines: 0,
        malformed_lines: 0,
        issue_examples: vec![],
        truncated_issue_count: 0,
    };
    Ok((records, report))
}

fn collect_genbank_like_gene_records(parsed: &[gb_io::seq::Seq]) -> Vec<GenomeGeneRecord> {
    let mut records: Vec<GenomeGeneRecord> = vec![];
    for (record_idx, seq) in parsed.iter().enumerate() {
        let chromosome = genbank_record_chromosome(seq, record_idx);
        for feature in &seq.features {
            let kind = feature.kind.to_string();
            if !is_genbank_feature_kind_indexed(&kind) {
                continue;
            }
            let Ok((raw_from, raw_to)) = feature.location.find_bounds() else {
                continue;
            };
            if raw_from < 0 || raw_to < 0 {
                continue;
            }
            let mut start_0based = raw_from as usize;
            let mut end_0based = raw_to as usize;
            if end_0based < start_0based {
                std::mem::swap(&mut start_0based, &mut end_0based);
            }
            let attrs = genbank_feature_attributes(feature);
            let biotype = normalize_genbank_feature_biotype(&kind, &attrs);
            let gene_name = pick_gene_name(&attrs).or_else(|| {
                pick_annotation_attribute(
                    &attrs,
                    &[
                        "label",
                        "product",
                        "note",
                        "standard_name",
                        "bound_moiety",
                        "regulatory_class",
                    ],
                )
            });
            let mut gene_id = pick_gene_id(&attrs);
            if gene_id.is_none() {
                gene_id = Some(format!(
                    "{}:{}:{}-{}",
                    kind.to_ascii_lowercase(),
                    chromosome,
                    start_0based + 1,
                    end_0based + 1
                ));
            }
            let strand = Some(if feature_is_reverse(feature) {
                '-'
            } else {
                '+'
            });
            records.push(GenomeGeneRecord {
                chromosome: chromosome.clone(),
                start_1based: start_0based + 1,
                end_1based: end_0based + 1,
                strand,
                gene_id,
                gene_name,
                biotype,
            });
        }
    }
    records.sort_by(|a, b| {
        let a_name = a
            .gene_name
            .as_deref()
            .or(a.gene_id.as_deref())
            .unwrap_or(&a.chromosome);
        let b_name = b
            .gene_name
            .as_deref()
            .or(b.gene_id.as_deref())
            .unwrap_or(&b.chromosome);
        a_name
            .cmp(b_name)
            .then(a.chromosome.cmp(&b.chromosome))
            .then(a.start_1based.cmp(&b.start_1based))
            .then(a.end_1based.cmp(&b.end_1based))
    });
    records
}

fn push_annotation_parse_issue(
    issue_examples: &mut Vec<AnnotationParseIssue>,
    line: usize,
    reason: &str,
    context: &str,
) {
    if issue_examples.len() >= ANNOTATION_PARSE_ISSUE_LIMIT {
        return;
    }
    let mut normalized = context.replace('\t', " ");
    normalized = normalized.trim().to_string();
    let context = if normalized.chars().count() > ANNOTATION_PARSE_CONTEXT_CHARS {
        let clipped: String = normalized
            .chars()
            .take(ANNOTATION_PARSE_CONTEXT_CHARS)
            .collect();
        format!("{clipped}...")
    } else {
        normalized
    };
    issue_examples.push(AnnotationParseIssue {
        line,
        reason: reason.to_string(),
        context,
    });
}

fn genbank_record_chromosome(seq: &gb_io::seq::Seq, record_idx: usize) -> String {
    let from_version = seq
        .version
        .as_ref()
        .map(|v| v.trim())
        .filter(|v| !v.is_empty())
        .map(str::to_string);
    let from_accession = seq
        .accession
        .as_ref()
        .map(|v| v.trim())
        .filter(|v| !v.is_empty())
        .map(str::to_string);
    let from_name = seq
        .name
        .as_ref()
        .map(|v| v.trim())
        .filter(|v| !v.is_empty())
        .map(str::to_string);
    from_version
        .or(from_accession)
        .or(from_name)
        .unwrap_or_else(|| format!("record_{}", record_idx + 1))
}

fn is_genbank_feature_kind_indexed(raw: &str) -> bool {
    let lower = raw.trim().to_ascii_lowercase();
    if lower.is_empty() {
        return false;
    }
    if lower == "source" {
        return false;
    }
    true
}

fn genbank_feature_attributes(feature: &gb_io::seq::Feature) -> HashMap<String, String> {
    let mut attrs = HashMap::new();
    for (key, value) in &feature.qualifiers {
        let key = key.trim().to_ascii_lowercase();
        if key.is_empty() {
            continue;
        }
        let Some(raw) = value.as_ref() else {
            continue;
        };
        if let Some(normalized) = normalize_annotation_attribute_value(raw) {
            attrs.entry(key).or_insert(normalized);
        }
    }
    attrs
}

fn normalize_genbank_feature_biotype(
    feature_kind: &str,
    attrs: &HashMap<String, String>,
) -> Option<String> {
    let kind = feature_kind.trim().to_ascii_lowercase();
    if kind.is_empty() {
        return None;
    }
    if kind == "regulatory"
        && let Some(class) = attrs.get("regulatory_class").map(|v| v.trim())
        && !class.is_empty()
    {
        return Some(class.to_ascii_lowercase());
    }
    if kind == "rep_origin" {
        return Some("origin_of_replication".to_string());
    }
    if kind == "misc_feature" {
        for key in ["label", "note"] {
            if let Some(value) = attrs.get(key) {
                let lower = value.to_ascii_lowercase();
                if lower.contains("ltr") {
                    return Some("ltr".to_string());
                }
                if lower.contains("itr") {
                    return Some("itr".to_string());
                }
                if lower.contains("origin") || lower.contains(" ori") || lower.starts_with("ori") {
                    return Some("origin_of_replication".to_string());
                }
                if lower.contains("promoter") {
                    return Some("promoter".to_string());
                }
                if lower.contains("marker") || lower.contains("selection") {
                    return Some("selectable_marker".to_string());
                }
            }
        }
    }
    Some(kind)
}

fn is_gene_feature_kind(raw: &str) -> bool {
    let lower = raw.trim().to_ascii_lowercase();
    lower == "gene" || lower == "pseudogene" || lower.ends_with("_gene")
}

fn parse_annotation_coordinate(raw: &str) -> Option<usize> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return None;
    }
    let stripped = trimmed.trim_start_matches(['<', '>', '=']);
    if stripped.is_empty() {
        return None;
    }
    let no_commas = stripped.replace(',', "");
    if let Ok(v) = no_commas.parse::<usize>() {
        return (v > 0).then_some(v);
    }
    let prefix_digits: String = no_commas
        .chars()
        .take_while(|ch| ch.is_ascii_digit())
        .collect();
    if prefix_digits.is_empty() {
        None
    } else {
        prefix_digits.parse::<usize>().ok().filter(|v| *v > 0)
    }
}

fn normalize_transcript_id(raw: &str) -> String {
    raw.trim().to_string()
}

fn normalize_gene_match_token(raw: &str) -> String {
    let trimmed = raw.trim();
    let core = trimmed
        .split_once('.')
        .map(|(left, _)| left)
        .unwrap_or(trimmed);
    core.to_ascii_uppercase()
}

fn normalize_chromosome_token(raw: &str) -> String {
    let canonical_source =
        accession_style_chromosome_alias(raw).unwrap_or_else(|| raw.trim().to_string());
    let trimmed = canonical_source.trim().to_ascii_lowercase();
    let without_chr = trimmed.strip_prefix("chr").unwrap_or(&trimmed);
    let canonical = match without_chr {
        "m" | "mt" => "mt",
        other => other,
    };
    let stripped_zeros = canonical.trim_start_matches('0');
    if stripped_zeros.is_empty() {
        "0".to_string()
    } else {
        stripped_zeros.to_string()
    }
}

fn chromosome_lookup_candidates(raw: &str) -> Vec<String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return vec![];
    }
    let mut candidates = BTreeSet::new();
    candidates.insert(trimmed.to_string());
    if let Some(stripped) = trimmed
        .strip_prefix("chr")
        .or_else(|| trimmed.strip_prefix("Chr"))
        .or_else(|| trimmed.strip_prefix("CHR"))
    {
        if !stripped.trim().is_empty() {
            candidates.insert(stripped.trim().to_string());
        }
    } else {
        candidates.insert(format!("chr{trimmed}"));
    }

    let mut push_common_aliases = |alias: &str| {
        let normalized = normalize_chromosome_token(alias);
        if normalized.is_empty() {
            return;
        }
        match normalized.as_str() {
            "x" => {
                candidates.insert("X".to_string());
                candidates.insert("chrX".to_string());
            }
            "y" => {
                candidates.insert("Y".to_string());
                candidates.insert("chrY".to_string());
            }
            "mt" => {
                candidates.insert("MT".to_string());
                candidates.insert("M".to_string());
                candidates.insert("chrMT".to_string());
                candidates.insert("chrM".to_string());
            }
            other => {
                candidates.insert(other.to_string());
                candidates.insert(format!("chr{other}"));
            }
        }
    };

    push_common_aliases(trimmed);
    if let Some(alias) = accession_style_chromosome_alias(trimmed) {
        push_common_aliases(&alias);
    }
    candidates.into_iter().collect()
}

fn chromosome_match_tokens(raw: &str) -> BTreeSet<String> {
    let mut tokens = BTreeSet::new();
    let normalized = normalize_chromosome_token(raw);
    if !normalized.is_empty() {
        tokens.insert(normalized);
    }
    if let Some(alias) = accession_style_chromosome_alias(raw) {
        let alias_normalized = normalize_chromosome_token(&alias);
        if !alias_normalized.is_empty() {
            tokens.insert(alias_normalized);
        }
    }
    tokens
}

fn accession_style_chromosome_alias(raw: &str) -> Option<String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return None;
    }
    let upper = trimmed.to_ascii_uppercase();
    let without_version = upper.split('.').next().unwrap_or(&upper);
    let suffix = without_version
        .strip_prefix("NC_")
        .or_else(|| without_version.strip_prefix("CM"))?;
    if suffix.is_empty() || !suffix.chars().all(|ch| ch.is_ascii_digit()) {
        return None;
    }
    let normalized = suffix.trim_start_matches('0');
    Some(match normalized {
        "" => "0".to_string(),
        "23" => "x".to_string(),
        "24" => "y".to_string(),
        "12920" => "mt".to_string(),
        other => other.to_string(),
    })
}

fn chromosome_names_match(expected: &str, actual: &str) -> bool {
    if expected.eq_ignore_ascii_case(actual) {
        return true;
    }
    let expected_tokens = chromosome_match_tokens(expected);
    let actual_tokens = chromosome_match_tokens(actual);
    expected_tokens
        .iter()
        .any(|token| actual_tokens.contains(token))
}

fn pick_gene_name(attrs: &HashMap<String, String>) -> Option<String> {
    pick_annotation_attribute(
        attrs,
        &[
            "gene_name",
            "name",
            "gene_symbol",
            "symbol",
            "gene",
            "locus_tag",
            "standard_name",
        ],
    )
}

fn pick_transcript_gene_name(attrs: &HashMap<String, String>) -> Option<String> {
    // In NCBI GFF3, Name on an mRNA is the transcript accession while gene is
    // the gene symbol. Do not silently relabel an NM_/XM_ accession as a gene.
    pick_annotation_attribute(
        attrs,
        &[
            "gene_name",
            "gene",
            "gene_symbol",
            "symbol",
            "locus_tag",
            "standard_name",
        ],
    )
}

fn pick_transcript_gene_id(
    attrs: &HashMap<String, String>,
    is_transcript_row: bool,
) -> Option<String> {
    // A top-level NCBI mRNA points at gene-* through Parent. Child exon/CDS
    // rows instead point at rna-*; those relationship IDs are never gene IDs.
    let keys: &[&str] = if is_transcript_row {
        &["gene_id", "parent", "gene", "geneid", "locus_tag"]
    } else {
        &["gene_id", "gene", "geneid", "locus_tag"]
    };
    pick_annotation_attribute(attrs, keys)
        .or_else(|| pick_gene_id_from_dbxref(attrs))
        .map(normalize_gene_id)
}

fn pick_gene_id(attrs: &HashMap<String, String>) -> Option<String> {
    let direct = pick_annotation_attribute(
        attrs,
        &[
            "gene_id",
            "id",
            "gene",
            "locus_tag",
            "geneid",
            "transcript_id",
        ],
    );
    direct
        .or_else(|| pick_gene_id_from_dbxref(attrs))
        .map(normalize_gene_id)
}

fn pick_gene_biotype(attrs: &HashMap<String, String>) -> Option<String> {
    pick_annotation_attribute(
        attrs,
        &[
            "gene_biotype",
            "gene_type",
            "biotype",
            "transcript_biotype",
            "transcript_type",
        ],
    )
}

fn pick_gene_id_from_dbxref(attrs: &HashMap<String, String>) -> Option<String> {
    let raw = attrs
        .get("dbxref")
        .or_else(|| attrs.get("db_xref"))
        .or_else(|| attrs.get("xref"))?;
    for token in raw.split(',').map(str::trim).filter(|v| !v.is_empty()) {
        if let Some((key, value)) = token.split_once(':') {
            let k = key.trim().to_ascii_lowercase();
            let v = value.trim();
            if v.is_empty() {
                continue;
            }
            if matches!(
                k.as_str(),
                "geneid" | "gene" | "ensembl_gene_id" | "ensemblgene" | "hgnc" | "locus_tag"
            ) {
                return Some(v.to_string());
            }
        } else {
            return Some(token.to_string());
        }
    }
    None
}

fn normalize_gene_id(raw: String) -> String {
    let trimmed = raw.trim();
    if let Some((prefix, rest)) = trimmed.split_once(':') {
        let p = prefix.trim().to_ascii_lowercase();
        if matches!(p.as_str(), "gene" | "geneid" | "id") {
            let rest = rest.trim();
            if !rest.is_empty() {
                return rest.to_string();
            }
        }
    }
    trimmed.to_string()
}

fn pick_annotation_attribute(attrs: &HashMap<String, String>, keys: &[&str]) -> Option<String> {
    keys.iter()
        .filter_map(|key| attrs.get(*key))
        .find(|value| !value.trim().is_empty())
        .cloned()
}

fn split_annotation_attributes(raw: &str) -> Vec<String> {
    let mut fields: Vec<String> = vec![];
    let mut current = String::new();
    let mut in_quotes = false;
    let mut escape = false;
    for ch in raw.chars() {
        if escape {
            current.push(ch);
            escape = false;
            continue;
        }
        match ch {
            '\\' if in_quotes => {
                current.push(ch);
                escape = true;
            }
            '"' => {
                in_quotes = !in_quotes;
                current.push(ch);
            }
            ';' if !in_quotes => {
                let field = current.trim();
                if !field.is_empty() {
                    fields.push(field.to_string());
                }
                current.clear();
            }
            _ => current.push(ch),
        }
    }
    let tail = current.trim();
    if !tail.is_empty() {
        fields.push(tail.to_string());
    }
    fields
}

fn normalize_annotation_attribute_value(raw: &str) -> Option<String> {
    let mut cleaned = raw
        .trim()
        .trim_matches('"')
        .trim()
        .trim_end_matches(',')
        .trim()
        .to_string();
    cleaned = cleaned
        .replace("\\\"", "\"")
        .replace("\\;", ";")
        .replace("\\,", ",");
    cleaned = cleaned.trim().trim_matches('"').trim().to_string();
    if cleaned.is_empty() {
        return None;
    }
    if cleaned.is_empty() {
        None
    } else {
        Some(cleaned)
    }
}

fn parse_annotation_attributes(raw: &str) -> HashMap<String, String> {
    let mut map = HashMap::new();
    for part in split_annotation_attributes(raw) {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        if let Some((key, value)) = part.split_once('=') {
            let key = key.trim().to_ascii_lowercase();
            if !key.is_empty()
                && let Some(value) = normalize_annotation_attribute_value(value)
            {
                map.entry(key).or_insert(value);
            }
            continue;
        }
        let mut pieces = part.splitn(2, char::is_whitespace);
        let key = pieces
            .next()
            .unwrap_or_default()
            .trim()
            .to_ascii_lowercase();
        let value = pieces.next().unwrap_or_default();
        if !key.is_empty()
            && let Some(value) = normalize_annotation_attribute_value(value)
        {
            map.entry(key).or_insert(value);
        }
    }
    map
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{Compression, write::GzEncoder};
    use std::env;
    #[cfg(unix)]
    use std::os::unix::fs::PermissionsExt;
    use std::sync::{Mutex, OnceLock, mpsc};
    use std::thread;
    use tempfile::tempdir;

    struct EnvVarGuard {
        key: String,
        original: Option<String>,
    }

    impl EnvVarGuard {
        fn set(key: &str, value: &str) -> Self {
            let original = env::var(key).ok();
            unsafe {
                env::set_var(key, value);
            }
            Self {
                key: key.to_string(),
                original,
            }
        }
    }

    impl Drop for EnvVarGuard {
        fn drop(&mut self) {
            match &self.original {
                Some(value) => unsafe {
                    env::set_var(&self.key, value);
                },
                None => unsafe {
                    env::remove_var(&self.key);
                },
            }
        }
    }

    fn cache_dir_env_lock() -> &'static Mutex<()> {
        static LOCK: OnceLock<Mutex<()>> = OnceLock::new();
        LOCK.get_or_init(|| Mutex::new(()))
    }

    fn write_gzip(path: &Path, text: &str) {
        let file = File::create(path).unwrap();
        let mut encoder = GzEncoder::new(file, Compression::default());
        encoder.write_all(text.as_bytes()).unwrap();
        encoder.finish().unwrap();
    }

    fn write_discovery_catalog_entry(path: &Path, genome_id: &str) {
        let base = path.parent().expect("catalog parent");
        fs::create_dir_all(base).unwrap();
        let fasta = base.join(format!("{genome_id}.fa"));
        let ann = base.join(format!("{genome_id}.gb"));
        fs::write(&fasta, format!(">{genome_id}\nACGT\n")).unwrap();
        fs::write(
            &ann,
            format!(
                "LOCUS       {}\nFEATURES             Location/Qualifiers\n",
                genome_id
            ),
        )
        .unwrap();
        let catalog = format!(
            r#"{{
  "{genome_id}": {{
    "description": "{genome_id}",
    "sequence_local": {},
    "annotations_local": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann)
        );
        fs::write(path, catalog).unwrap();
    }

    fn write_multi_member_gzip(path: &Path, members: &[&str]) {
        File::create(path).unwrap();
        for member in members {
            let file = OpenOptions::new().append(true).open(path).unwrap();
            let mut encoder = GzEncoder::new(file, Compression::default());
            encoder.write_all(member.as_bytes()).unwrap();
            encoder.finish().unwrap();
        }
    }

    fn file_url(path: &Path) -> String {
        format!("file://{}", path.display())
    }

    fn write_prepared_cache_install(root: &Path, genome_id: &str) -> (PathBuf, PathBuf) {
        let install_dir = root.join(sanitize_for_path(genome_id));
        fs::create_dir_all(&install_dir).unwrap();
        let sequence_path = install_dir.join("sequence.fa");
        let annotation_path = install_dir.join("annotation.gtf");
        let fasta_index_path = install_dir.join("sequence.fa.fai");
        let gene_index_path = install_dir.join("genes.json");
        let transcript_index_path = install_dir.join("transcripts.json");
        let blast_prefix = install_dir.join("blastdb").join("genome");
        fs::create_dir_all(blast_prefix.parent().unwrap()).unwrap();
        fs::write(&sequence_path, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &annotation_path,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .unwrap();
        fs::write(&fasta_index_path, "chr1\t8\t6\t8\t9\n").unwrap();
        fs::write(&gene_index_path, "[]").unwrap();
        fs::write(&transcript_index_path, "[]").unwrap();
        fs::write(blast_prefix.with_extension("nhr"), "nhr").unwrap();
        fs::write(blast_prefix.with_extension("nin"), "nin").unwrap();
        fs::write(blast_prefix.with_extension("nsq"), "nsq").unwrap();
        let manifest_path = install_dir.join("manifest.json");
        let manifest = GenomeInstallManifest {
            genome_id: genome_id.to_string(),
            sequence_source: sequence_path.display().to_string(),
            annotation_source: annotation_path.display().to_string(),
            sequence_source_type: Some("local".to_string()),
            annotation_source_type: Some("local".to_string()),
            sequence_sha1: Some("seqsha".to_string()),
            annotation_sha1: Some("annsha".to_string()),
            sequence_path: canonical_or_display(&sequence_path),
            annotation_path: canonical_or_display(&annotation_path),
            fasta_index_path: canonical_or_display(&fasta_index_path),
            gene_index_path: Some(canonical_or_display(&gene_index_path)),
            gene_index_sha256: None,
            transcript_index_path: Some(canonical_or_display(&transcript_index_path)),
            blast_db_prefix: Some(canonical_or_display(&blast_prefix)),
            blast_index_executable: Some("makeblastdb".to_string()),
            blast_indexed_at_unix_ms: Some(123),
            blast_index_kind: BlastDatabaseIndexKind::GenomicDna,
            blast_masking: Some("not_recorded".to_string()),
            installed_at_unix_ms: 456,
        };
        GenomeCatalog::write_manifest(&manifest_path, &manifest).unwrap();
        (install_dir, blast_prefix)
    }

    fn write_toy_prepare_catalog(
        root: &Path,
        sequence_source: &Path,
        annotation_source: &Path,
        cache_dir: &Path,
    ) -> GenomeCatalog {
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(sequence_source),
            serde_json::json!(annotation_source),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).expect("write catalog");
        GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).expect("load catalog")
    }

    #[test]
    fn catalog_fixture_preserves_windows_paths_as_json_strings() {
        let temp = tempdir().unwrap();
        // These are JSON values, not files to access on the current host.
        let sequence = Path::new(r#"C:\Users\O'Brien\sequence "quoted".fa"#);
        let annotation = Path::new(r"\\server\share\gene models.gtf");
        let cache = Path::new(r"\\?\C:\GENtle cache");
        let catalog = write_toy_prepare_catalog(temp.path(), sequence, annotation, cache);
        let entry = &catalog.entries["ToyGenome"];
        assert_eq!(entry.sequence_local.as_deref(), sequence.to_str());
        assert_eq!(entry.annotations_local.as_deref(), annotation.to_str());
        assert_eq!(entry.cache_dir.as_deref(), cache.to_str());
    }

    #[cfg(unix)]
    fn write_executable_script(path: &Path, body: &str) {
        fs::write(path, body).expect("write executable script");
        let mut perms = fs::metadata(path).expect("script metadata").permissions();
        perms.set_mode(0o755);
        fs::set_permissions(path, perms).expect("set executable permissions");
    }

    #[test]
    fn async_blast_probe_cancellation_prevents_spawn() {
        // Synthetic missing executable; a pre-cancelled probe must not try it.
        let error = bounded_command_output_with_cancel(
            &mut Command::new("__gentle_unstarted_probe__"),
            "synthetic probe",
            Duration::from_secs(5),
            &mut || true,
        )
        .unwrap_err();
        assert!(error.contains("cancelled before spawn"));
    }

    #[cfg(unix)]
    #[test]
    fn async_blast_probe_cancellation_reaps_the_running_child() {
        // Shell built-ins only, no descendant process or external biological tool.
        let mut command = Command::new("sh");
        command.args(["-c", "while :; do :; done"]);
        let mut checks = 0;
        let error = bounded_command_output_with_cancel(
            &mut command,
            "synthetic probe",
            Duration::from_secs(5),
            &mut || {
                checks += 1;
                checks > 1
            },
        )
        .unwrap_err();
        assert!(error.contains("cancelled during probe"));
    }

    #[test]
    fn test_blast_external_binary_preflight_reports_missing_tools() {
        let report = blast_external_binary_preflight_report_with_executables(
            "__gentle_missing_blastn__".to_string(),
            "__gentle_missing_makeblastdb__".to_string(),
        );
        assert_eq!(report.schema, "gentle.blast_external_binary_preflight.v1");
        assert_eq!(report.blastn.tool, "blastn");
        assert_eq!(report.makeblastdb.tool, "makeblastdb");
        assert!(!report.blastn.found);
        assert!(!report.makeblastdb.found);
        assert_eq!(report.blastn.executable, "__gentle_missing_blastn__");
        assert_eq!(
            report.makeblastdb.executable,
            "__gentle_missing_makeblastdb__"
        );
    }

    #[cfg(unix)]
    #[test]
    fn test_blast_external_binary_preflight_reports_version_and_path_for_configured_tools() {
        let td = tempdir().expect("tempdir");
        let fake_blastn = td.path().join("fake_blastn");
        let fake_makeblastdb = td.path().join("fake_makeblastdb");
        write_executable_script(
            &fake_blastn,
            "#!/bin/sh\necho \"blastn: fake 1.2.3\"; exit 0\n",
        );
        write_executable_script(
            &fake_makeblastdb,
            "#!/bin/sh\necho \"makeblastdb: fake 4.5.6\"; exit 0\n",
        );

        let report = blast_external_binary_preflight_report_with_executables(
            fake_blastn.to_string_lossy().to_string(),
            fake_makeblastdb.to_string_lossy().to_string(),
        );
        assert!(report.blastn.found);
        assert!(report.makeblastdb.found);
        assert!(report.blastn.version_probe_ok);
        assert!(report.makeblastdb.version_probe_ok);
        assert!(
            report
                .blastn
                .version
                .as_deref()
                .unwrap_or_default()
                .contains("fake 1.2.3")
        );
        assert!(
            report
                .makeblastdb
                .version
                .as_deref()
                .unwrap_or_default()
                .contains("fake 4.5.6")
        );
        assert!(report.blastn.resolved_path.is_some());
        assert!(report.makeblastdb.resolved_path.is_some());
    }

    #[cfg(unix)]
    #[test]
    fn complete_blast_sets_subject_limit_above_validated_database_sequence_count() {
        let _lock = genbank_env_lock()
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        let td = tempdir().expect("tempdir");
        let root = td.path().join("cache");
        let (install_dir, _blast_prefix) = write_prepared_cache_install(&root, "ToyGenome");
        let catalog_path = td.path().join("catalog.json");
        fs::write(
            &catalog_path,
            format!(
                r#"{{
  "ToyGenome": {{
    "description": "synthetic exhaustive BLAST fixture",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
                serde_json::json!(install_dir.join("sequence.fa")),
                serde_json::json!(install_dir.join("annotation.gtf")),
                serde_json::json!(root)
            ),
        )
        .expect("write catalog");
        let blastdbcmd = td.path().join("blastdbcmd.sh");
        write_executable_script(
            &blastdbcmd,
            "#!/bin/sh\nif [ \"$1\" = '-version' ]; then echo 'blastdbcmd: fake 1.0'; exit 0; fi\nif [ \"$1\" = '-db' ] && [ \"$3\" = '-info' ]; then printf 'Database: synthetic\\nBLASTDB Version: 5\\n\\t3 sequences; 220 total letters\\n'; exit 0; fi\nexit 2\n",
        );
        let blastn = td.path().join("blastn.sh");
        write_executable_script(
            &blastn,
            "#!/bin/sh\nif [ \"$1\" = '-version' ]; then echo 'blastn: fake 1.0'; exit 0; fi\nexit 0\n",
        );
        let _blastdbcmd =
            EnvVarGuard::set(BLASTDBCMD_ENV_BIN, blastdbcmd.to_string_lossy().as_ref());
        let _blastn = EnvVarGuard::set(BLASTN_ENV_BIN, blastn.to_string_lossy().as_ref());
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let report = catalog
            .blast_sequence_complete_with_cache(
                "ToyGenome",
                "ACGTACGTACGTACGTACGT",
                20,
                Some("blastn-short"),
                None,
            )
            .expect("complete BLAST search");
        assert!(
            report
                .command
                .windows(2)
                .any(|row| row == ["-max_target_seqs", "4"])
        );
        assert!(
            report
                .command
                .windows(2)
                .any(|row| row == ["-outfmt", BLASTN_OUTFMT_FIELDS])
        );
        let aligned = catalog
            .blast_sequence_complete_aligned_with_cache(
                "ToyGenome",
                "ACGTACGTACGTACGTACGT",
                20,
                Some("blastn-short"),
                None,
            )
            .expect("complete aligned BLAST search");
        assert!(
            aligned
                .command
                .windows(2)
                .any(|row| row == ["-outfmt", BLASTN_ALIGNED_OUTFMT_FIELDS])
        );
        let launched = td.path().join("launched");
        write_executable_script(
            &blastn,
            &format!(
                "#!/bin/sh\nif [ \"$1\" = '-version' ]; then echo 'blastn: fake 1.0'; exit 0; fi\ntouch '{}'\nexec sleep 30\n",
                launched.display()
            ),
        );
        let started = std::time::Instant::now();
        let cancelled = catalog
            .blast_sequence_complete_aligned_with_cache_and_cancel(
                "ToyGenome",
                "ACGTACGTACGTACGTACGT",
                20,
                Some("blastn"),
                None,
                &mut || launched.exists(),
            )
            .expect_err("cancel the running aligned search");
        assert!(launched.exists());
        assert!(is_blast_cancelled_error(&cancelled), "{cancelled}");
        assert!(started.elapsed() < std::time::Duration::from_secs(10));
    }

    #[cfg(unix)]
    #[test]
    fn transcriptome_cdna_resource_prepares_inspects_and_supports_exhaustive_blast_offline() {
        let _lock = genbank_env_lock()
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        let td = tempdir().expect("tempdir");
        let source_fasta = td.path().join("toy.cdna.fa");
        fs::write(
            &source_fasta,
            ">ENST00000465287.1 cdna chromosome:GRCh38:22:31337055:31345000:1 gene:ENSG00000100105.18 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:PATZ1 description:POZ/BTB and AT hook containing zinc finger 1 [Source:HGNC Symbol;Acc:HGNC:13071]\nACGTACGTACGTACGTACGT\n>ENST00000266269.10 cdna chromosome:GRCh38:22:30976746:30987045:1 gene:ENSG00000100320.23 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:RBFOX2 description:RNA binding fox-1 homolog 2\nTTTTCCCCAAAAGGGG\n",
        )
        .expect("write cDNA FASTA");
        let cache_dir = td.path().join("cache");
        let catalog_path = td.path().join("catalog.json");
        fs::write(
            &catalog_path,
            format!(
                r#"{{
  "Human GRCh38 Ensembl 116 cDNA": {{
    "description": "synthetic whole-cDNA fixture",
    "sequence_local": {},
    "cache_dir": {},
    "blast_index_kind": "transcriptome_cdna",
    "reference_name": "Homo_sapiens.GRCh38.cdna.all",
    "reference_release": "Ensembl 116",
    "blast_masking": "unmasked"
  }}
}}"#,
                serde_json::json!(source_fasta),
                serde_json::json!(cache_dir)
            ),
        )
        .expect("write catalog");

        let makeblastdb = td.path().join("makeblastdb.sh");
        write_executable_script(
            &makeblastdb,
            "#!/bin/sh\nout=''\nwhile [ \"$#\" -gt 0 ]; do\n  if [ \"$1\" = '-out' ]; then shift; out=\"$1\"; fi\n  shift\ndone\nmkdir -p \"$(dirname \"$out\")\"\nprintf nhr > \"${out}.nhr\"\nprintf nin > \"${out}.nin\"\nprintf nsq > \"${out}.nsq\"\n",
        );
        let blastdbcmd = td.path().join("blastdbcmd.sh");
        write_executable_script(
            &blastdbcmd,
            "#!/bin/sh\nif [ \"$1\" = '-version' ]; then echo 'blastdbcmd: fake 1.0'; exit 0; fi\nif [ \"$1\" = '-db' ] && [ \"$3\" = '-info' ]; then printf 'Database: synthetic cDNA\\nBLASTDB Version: 5\\n\\t2 sequences; 36 total letters\\n'; exit 0; fi\nexit 2\n",
        );
        let blastn = td.path().join("blastn.sh");
        write_executable_script(
            &blastn,
            "#!/bin/sh\nif [ \"$1\" = '-version' ]; then echo 'blastn: fake 1.0'; exit 0; fi\nexit 0\n",
        );
        let _makeblastdb = crate::tool_overrides::ScopedToolOverrideGuard::set(
            MAKEBLASTDB_ENV_BIN,
            makeblastdb.to_string_lossy().as_ref(),
        );
        let _blastdbcmd = crate::tool_overrides::ScopedToolOverrideGuard::set(
            BLASTDBCMD_ENV_BIN,
            blastdbcmd.to_string_lossy().as_ref(),
        );
        let _blastn = crate::tool_overrides::ScopedToolOverrideGuard::set(
            BLASTN_ENV_BIN,
            blastn.to_string_lossy().as_ref(),
        );

        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let prepared = catalog
            .prepare_blast_sequence_resource("Human GRCh38 Ensembl 116 cDNA", None)
            .expect("prepare cDNA resource");
        assert_eq!(prepared.schema, PREPARE_BLAST_SEQUENCE_RESOURCE_SCHEMA);
        assert_eq!(
            prepared.index_kind,
            BlastDatabaseIndexKind::TranscriptomeCdna
        );
        assert_eq!(
            prepared.reference_name.as_deref(),
            Some("Homo_sapiens.GRCh38.cdna.all")
        );
        assert_eq!(prepared.reference_release.as_deref(), Some("Ensembl 116"));
        assert_eq!(prepared.masking, "unmasked");
        assert!(prepared.blast_index_ready);
        assert_eq!(prepared.inspection.validation_status, "valid");
        assert_eq!(prepared.inspection.sequence_count, Some(2));
        assert!(prepared.inspection.content_fingerprint.is_some());
        assert_eq!(prepared.inspection.subject_annotation_status, "ready");
        assert_eq!(prepared.inspection.subject_annotation_record_count, 2);
        assert_eq!(prepared.inspection.subject_annotation_annotated_count, 2);
        assert!(prepared.inspection.subject_annotation_fingerprint.is_some());
        assert!(
            prepared
                .subject_annotation_index_path
                .as_deref()
                .is_some_and(|path| Path::new(path).exists())
        );

        let install_dir = cache_dir.join("human_grch38_ensembl_116_cdna");
        assert!(
            install_dir
                .join(BLAST_SEQUENCE_RESOURCE_MANIFEST_FILE)
                .exists()
        );
        assert!(!install_dir.join("manifest.json").exists());
        assert!(!install_dir.join("annotation.gtf").exists());
        assert!(!install_dir.join("genes.json").exists());

        let inspection = catalog
            .inspect_blast_sequence_resource("Human GRCh38 Ensembl 116 cDNA", None)
            .unwrap()
            .expect("inspect cDNA resource");
        assert_eq!(
            inspection.index_kind,
            BlastDatabaseIndexKind::TranscriptomeCdna
        );
        assert_eq!(inspection.source_release.as_deref(), Some("Ensembl 116"));
        assert_eq!(inspection.subject_annotation_status, "ready");
        assert_eq!(
            inspection
                .subject_annotation_source_counts
                .get("ensembl_fasta_defline"),
            Some(&2)
        );
        assert!(
            inspection
                .compatible_operations
                .iter()
                .any(|operation| operation == "primers transcript-assay-specificity-plan")
        );

        let blast = catalog
            .blast_sequence_complete_with_cache(
                "Human GRCh38 Ensembl 116 cDNA",
                "ACGTACGTACGTACGTACGT",
                20,
                Some("blastn-short"),
                None,
            )
            .expect("exhaustive cDNA BLAST");
        assert!(
            blast
                .command
                .windows(2)
                .any(|row| row == ["-max_target_seqs", "3"])
        );

        let reused = catalog
            .prepare_blast_sequence_resource("Human GRCh38 Ensembl 116 cDNA", None)
            .expect("reuse cDNA resource");
        assert!(reused.reused_existing);

        let annotations = catalog
            .blast_subject_annotation_lookup("Human GRCh38 Ensembl 116 cDNA", None)
            .expect("load subject annotations");
        let patz1 = annotations
            .get("ENST00000465287")
            .expect("normalized transcript annotation");
        assert_eq!(patz1.transcript_id.as_deref(), Some("ENST00000465287.1"));
        assert_eq!(patz1.gene_id.as_deref(), Some("ENSG00000100105.18"));
        assert_eq!(patz1.gene_symbol.as_deref(), Some("PATZ1"));

        fs::write(
            prepared
                .subject_annotation_index_path
                .as_deref()
                .expect("subject annotation path"),
            "{}",
        )
        .expect("tamper annotation sidecar");
        let stale = catalog
            .inspect_blast_sequence_resource("Human GRCh38 Ensembl 116 cDNA", None)
            .unwrap()
            .expect("inspect stale cDNA annotations");
        assert_eq!(stale.subject_annotation_status, "stale");
    }

    #[cfg(unix)]
    #[test]
    fn transcriptome_cdna_resource_adoption_is_non_destructive_and_guards_prepare() {
        let _lock = genbank_env_lock()
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        let td = tempdir().expect("tempdir");
        let source_fasta = td.path().join("corrected.cdna.fa");
        fs::write(
            &source_fasta,
            ">ENST00000465287.1 cdna gene:ENSG00000100105.18 gene_symbol:PATZ1\nACGTACGTACGTACGTACGT\n>ENST00000266269.10 cdna gene:ENSG00000100320.23 gene_symbol:RBFOX2\nTTTTCCCCAAAAGGGG\n",
        )
        .expect("write corrected cDNA FASTA");
        let cache_dir = td.path().join("cache");
        let catalog_path = td.path().join("catalog.json");
        fs::write(
            &catalog_path,
            format!(
                r#"{{
  "Human GRCh38 Ensembl 116 cDNA": {{
    "description": "synthetic adoption fixture",
    "sequence_local": {},
    "cache_dir": {},
    "blast_index_kind": "transcriptome_cdna",
    "reference_name": "Homo_sapiens.GRCh38.cdna.all",
    "reference_release": "Ensembl 116",
    "blast_masking": "unmasked"
  }}
}}"#,
                serde_json::json!(source_fasta),
                serde_json::json!(cache_dir)
            ),
        )
        .expect("write catalog");
        let blast_prefix = td.path().join("existing_db/cdna");
        fs::create_dir_all(blast_prefix.parent().expect("db parent")).expect("create db dir");
        fs::write(blast_prefix.with_extension("nhr"), b"existing-nhr").expect("write nhr");
        fs::write(blast_prefix.with_extension("nin"), b"existing-nin").expect("write nin");
        fs::write(blast_prefix.with_extension("nsq"), b"existing-nsq").expect("write nsq");
        let index_fingerprint =
            blast_index_content_fingerprint(&collect_blast_index_files(&blast_prefix))
                .expect("fingerprint existing DB");
        let sequence_sha1 = compute_file_sha1(&source_fasta)
            .expect("fingerprint FASTA")
            .expect("FASTA sha1");

        let blastdbcmd = td.path().join("blastdbcmd.sh");
        write_executable_script(
            &blastdbcmd,
            "#!/bin/sh\nif [ \"$1\" = '-version' ]; then echo 'blastdbcmd: fake 1.0'; exit 0; fi\nif [ \"$1\" = '-db' ] && [ \"$3\" = '-info' ]; then printf 'Database: adopted cDNA\\nBLASTDB Version: 5\\n\\t2 sequences; 36 total letters\\n'; exit 0; fi\nif [ \"$1\" = '-db' ] && [ \"$3\" = '-entry' ]; then printf 'ENST00000465287.1 20\\nENST00000266269.10 16\\n'; exit 0; fi\nexit 2\n",
        );
        let makeblastdb = td.path().join("makeblastdb-must-not-run.sh");
        let makeblastdb_sentinel = td.path().join("makeblastdb-was-run");
        write_executable_script(
            &makeblastdb,
            &format!(
                "#!/bin/sh\nprintf called > '{}'\nexit 99\n",
                makeblastdb_sentinel.display()
            ),
        );
        let _blastdbcmd = crate::tool_overrides::ScopedToolOverrideGuard::set(
            BLASTDBCMD_ENV_BIN,
            blastdbcmd.to_string_lossy().as_ref(),
        );
        let _makeblastdb = crate::tool_overrides::ScopedToolOverrideGuard::set(
            MAKEBLASTDB_ENV_BIN,
            makeblastdb.to_string_lossy().as_ref(),
        );

        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let install_dir = cache_dir.join("human_grch38_ensembl_116_cdna");
        fs::create_dir_all(&install_dir).expect("create existing install dir");
        let legacy_manifest_path = install_dir.join("manifest.json");
        fs::write(&legacy_manifest_path, b"legacy manifest must survive")
            .expect("write legacy manifest");
        let manifest_path = install_dir.join(BLAST_SEQUENCE_RESOURCE_MANIFEST_FILE);

        let mismatch = catalog
            .adopt_blast_sequence_resource(
                "Human GRCh38 Ensembl 116 cDNA",
                source_fasta.to_string_lossy().as_ref(),
                blast_prefix.to_string_lossy().as_ref(),
                "sha256:not-the-database",
                Some(&sequence_sha1),
                true,
                None,
            )
            .expect_err("mismatched fingerprint must fail before writes");
        assert!(mismatch.contains("fingerprint mismatch"), "{mismatch}");
        assert!(!manifest_path.exists());

        let attested = catalog
            .adopt_blast_sequence_resource(
                "Human GRCh38 Ensembl 116 cDNA",
                source_fasta.to_string_lossy().as_ref(),
                blast_prefix.to_string_lossy().as_ref(),
                &index_fingerprint,
                None,
                false,
                None,
            )
            .expect("adopt existing cDNA database by operator attestation");
        assert!(!attested.verification.prepared_sequence_verified);
        assert_eq!(
            attested.verification.source_to_database_link_status,
            "attested"
        );
        assert!(
            attested
                .warnings
                .iter()
                .any(|warning| warning.contains("no expected SHA-1 was supplied"))
        );

        let adopted = catalog
            .adopt_blast_sequence_resource(
                "Human GRCh38 Ensembl 116 cDNA",
                source_fasta.to_string_lossy().as_ref(),
                blast_prefix.to_string_lossy().as_ref(),
                &index_fingerprint,
                Some(&sequence_sha1),
                true,
                None,
            )
            .expect("adopt existing cDNA database");
        assert_eq!(adopted.schema, BLAST_RESOURCE_ADOPTION_SCHEMA);
        assert!(adopted.legacy_manifest_preserved);
        assert!(adopted.verification.database_content_verified);
        assert!(adopted.verification.prepared_sequence_verified);
        assert_eq!(
            adopted.verification.source_to_database_link_status,
            "verified"
        );
        assert_eq!(
            adopted.verification.source_to_database_link_method,
            "accession_length_set"
        );
        assert_eq!(adopted.inspection.subject_annotation_status, "ready");
        assert_eq!(
            fs::read(&legacy_manifest_path).expect("read preserved legacy manifest"),
            b"legacy manifest must survive"
        );
        assert_eq!(
            blast_index_content_fingerprint(&collect_blast_index_files(&blast_prefix))
                .expect("fingerprint unchanged DB"),
            index_fingerprint
        );
        assert!(!makeblastdb_sentinel.exists());

        fs::write(
            blast_prefix.with_extension("nsq"),
            b"replacement-at-same-prefix",
        )
        .expect("replace one index component");
        let replacement_blocked = catalog
            .prepare_blast_sequence_resource("Human GRCh38 Ensembl 116 cDNA", None)
            .expect_err("same-prefix replacement must not be accepted implicitly");
        assert!(
            replacement_blocked.contains("changed at its content-bound database prefix"),
            "{replacement_blocked}"
        );
        assert!(!makeblastdb_sentinel.exists());
        let replaced = catalog
            .inspect_blast_sequence_resource("Human GRCh38 Ensembl 116 cDNA", None)
            .expect("inspect replaced DB")
            .expect("adopted resource remains registered");
        assert_eq!(replaced.validation_status, "invalid");
        assert!(
            replaced
                .warnings
                .iter()
                .any(|warning| warning.contains("content fingerprint does not match"))
        );
        fs::write(blast_prefix.with_extension("nsq"), b"existing-nsq")
            .expect("restore index component");
        assert_eq!(
            catalog
                .inspect_blast_sequence_resource("Human GRCh38 Ensembl 116 cDNA", None)
                .expect("inspect restored DB")
                .expect("restored resource remains registered")
                .validation_status,
            "valid"
        );

        let mut legacy_resource_manifest: serde_json::Value = serde_json::from_slice(
            &fs::read(&manifest_path).expect("read adopted resource manifest"),
        )
        .expect("parse adopted resource manifest");
        legacy_resource_manifest
            .as_object_mut()
            .expect("resource manifest object")
            .remove("blast_content_fingerprint");
        legacy_resource_manifest
            .as_object_mut()
            .expect("resource manifest object")
            .remove("blast_fingerprint_algorithm");
        fs::write(
            &manifest_path,
            serde_json::to_vec_pretty(&legacy_resource_manifest)
                .expect("serialize legacy resource manifest"),
        )
        .expect("write legacy resource manifest");

        let replacement_fasta = td.path().join("replacement.cdna.fa");
        fs::write(&replacement_fasta, ">replacement\nAAAA\n").expect("write replacement FASTA");
        fs::write(
            &catalog_path,
            format!(
                r#"{{
  "Human GRCh38 Ensembl 116 cDNA": {{
    "sequence_local": {},
    "cache_dir": {},
    "blast_index_kind": "transcriptome_cdna",
    "reference_name": "Homo_sapiens.GRCh38.cdna.all",
    "reference_release": "Ensembl 116",
    "blast_masking": "unmasked"
  }}
}}"#,
                serde_json::json!(replacement_fasta),
                serde_json::json!(cache_dir)
            ),
        )
        .expect("write changed-source catalog");
        let changed_catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let blocked = changed_catalog
            .prepare_blast_sequence_resource("Human GRCh38 Ensembl 116 cDNA", None)
            .expect_err("content-bound database replacement must require force");
        assert!(
            blocked.contains("refusing to delete or rebuild"),
            "{blocked}"
        );
        assert_eq!(
            blast_index_content_fingerprint(&collect_blast_index_files(&blast_prefix))
                .expect("fingerprint protected DB"),
            index_fingerprint
        );
        assert!(!makeblastdb_sentinel.exists());

        let forced = changed_catalog
            .prepare_blast_sequence_resource_with_options(
                "Human GRCh38 Ensembl 116 cDNA",
                None,
                true,
            )
            .expect("explicit force rebuild returns its failed-tool inspection report");
        assert!(!forced.blast_index_ready);
        assert!(makeblastdb_sentinel.exists());
    }

    #[test]
    fn ensembl_subject_annotation_parser_is_strict_species_agnostic_and_colon_safe() {
        let human = parse_ensembl_fasta_subject_annotation(
            "ENST00000215919.4 cdna chromosome:GRCh38:22:31337055:31345000:1 gene:ENSG00000005156.13 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:PATZ1 description:POZ/BTB protein: isoform [Source:HGNC Symbol;Acc:HGNC:13071]",
        );
        assert_eq!(
            human.annotation_source,
            BlastSubjectAnnotationSource::EnsemblFastaDefline
        );
        assert_eq!(
            human.transcript_stable_id.as_deref(),
            Some("ENST00000215919")
        );
        assert_eq!(human.gene_stable_id.as_deref(), Some("ENSG00000005156"));
        assert_eq!(human.gene_symbol.as_deref(), Some("PATZ1"));
        assert_eq!(
            human.description.as_deref(),
            Some("POZ/BTB protein: isoform [Source:HGNC Symbol;Acc:HGNC:13071]")
        );

        let no_symbol = parse_ensembl_fasta_subject_annotation(
            "ENST00000999999.1 ncrna chromosome:GRCh38:1:10:40:-1 gene:ENSG00000999999.2 gene_biotype:lncRNA transcript_biotype:lncRNA description:annotated non-coding RNA",
        );
        assert_eq!(
            no_symbol.annotation_source,
            BlastSubjectAnnotationSource::EnsemblFastaDefline
        );
        assert!(no_symbol.gene_symbol.is_none());

        for (header, transcript, gene) in [
            (
                "ENSMUST00000193812.2 cdna gene:ENSMUSG00000064341.1 gene_symbol:mt-Nd1",
                "ENSMUST00000193812",
                "ENSMUSG00000064341",
            ),
            (
                "ENSRNOT00000082536.1 cdna gene:ENSRNOG00000000001.7 gene_symbol:Tp73",
                "ENSRNOT00000082536",
                "ENSRNOG00000000001",
            ),
        ] {
            let annotation = parse_ensembl_fasta_subject_annotation(header);
            assert_eq!(
                annotation.annotation_source,
                BlastSubjectAnnotationSource::EnsemblFastaDefline
            );
            assert_eq!(annotation.transcript_stable_id.as_deref(), Some(transcript));
            assert_eq!(annotation.gene_stable_id.as_deref(), Some(gene));
        }

        for malformed in [
            "vendor.target gene:ENSG00000100105.18 gene_symbol:PATZ1",
            "ENST00000465287.1 cdna gene:not-an-ensembl-gene gene_symbol:PATZ1",
            "ENST00000465287.bad cdna gene:ENSG00000100105.18",
            "ENST00000465287.1 unexpected-token gene:ENSG00000100105.18",
        ] {
            let annotation = parse_ensembl_fasta_subject_annotation(malformed);
            assert_eq!(
                annotation.annotation_source,
                BlastSubjectAnnotationSource::Unavailable
            );
            assert!(annotation.gene_symbol.is_none());
            assert!(annotation.gene_id.is_none());
        }
    }

    #[test]
    fn genbank_subject_annotation_retains_accession_gene_and_db_xrefs() {
        let td = tempdir().expect("tempdir");
        let path = td.path().join("subject.gb");
        fs::write(
            &path,
            "LOCUS       PATZ1TEST                 12 bp    DNA     linear   SYN 01-JAN-2000\nDEFINITION  synthetic PATZ1 transcript.\nACCESSION   TEST000001\nVERSION     TEST000001.2\nFEATURES             Location/Qualifiers\n     gene            1..12\n                     /gene=\"PATZ1\"\n                     /db_xref=\"GeneID:23598\"\n                     /db_xref=\"HGNC:13071\"\nORIGIN\n        1 acgtacgtacgt\n//\n",
        )
        .expect("write GenBank subject");
        let annotations = normalize_genbank_blast_resource_if_needed(&path)
            .expect("normalize GenBank BLAST subject")
            .expect("detect GenBank BLAST subject");
        let annotation = &annotations[0];
        assert_eq!(
            annotation.annotation_source,
            BlastSubjectAnnotationSource::GenbankRecord
        );
        assert_eq!(annotation.record_id, "TEST000001.2");
        assert_eq!(annotation.gene_symbol.as_deref(), Some("PATZ1"));
        assert_eq!(
            annotation.db_xrefs,
            vec!["GeneID:23598".to_string(), "HGNC:13071".to_string()]
        );
        assert!(annotation.transcript_id.is_none());
        assert!(annotation.gene_id.is_none());
        assert!(
            fs::read_to_string(&path)
                .expect("read converted FASTA")
                .starts_with(">TEST000001.2\n")
        );
    }

    #[test]
    fn test_prepare_genome_once_and_extract_region() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta_gz = root.join("toy.fa.gz");
        let ann_gz = root.join("toy.gtf.gz");
        write_gzip(&fasta_gz, ">chr1\nACGT\nACGT\nACGT\n>II\nTTTT\nGGGG\n");
        write_gzip(
            &ann_gz,
            "chr1\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\"; gene_biotype \"protein_coding\";\n",
        );

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_remote": {},
    "annotations_remote": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(file_url(&fasta_gz)),
            serde_json::json!(file_url(&ann_gz)),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let first = catalog.prepare_genome_once("ToyGenome").unwrap();
        assert!(!first.reused_existing);
        assert!(Path::new(&first.sequence_path).exists());
        assert!(Path::new(&first.annotation_path).exists());
        assert!(Path::new(&first.fasta_index_path).exists());
        assert_eq!(first.cached_contig_count, 2);
        assert_eq!(first.cached_total_span_bp, 20);
        assert_eq!(first.cached_longest_contig.as_deref(), Some("chr1"));
        assert_eq!(first.cached_longest_contig_bp, Some(12));
        let manifest =
            GenomeCatalog::load_manifest(&cache_dir.join("toygenome").join("manifest.json"))
                .unwrap();
        assert!(
            manifest
                .sequence_sha1
                .as_ref()
                .map(|v| !v.is_empty())
                .unwrap_or(false)
        );
        assert!(
            manifest
                .annotation_sha1
                .as_ref()
                .map(|v| !v.is_empty())
                .unwrap_or(false)
        );
        let gene_index_path = manifest
            .gene_index_path
            .expect("gene index path should be set");
        assert!(Path::new(&gene_index_path).exists());

        let inspection = catalog
            .inspect_prepared_genome("ToyGenome", None)
            .unwrap()
            .expect("inspection should exist");
        assert!(inspection.sequence_present);
        assert!(inspection.annotation_present);
        assert!(inspection.fasta_index_ready);
        assert!(inspection.gene_index_ready);
        assert_eq!(inspection.cached_contig_count, 2);
        assert_eq!(inspection.cached_total_span_bp, 20);
        assert_eq!(inspection.cached_longest_contig.as_deref(), Some("chr1"));
        assert_eq!(inspection.cached_longest_contig_bp, Some(12));
        assert_eq!(
            inspection.cached_contig_preview,
            vec!["chr1".to_string(), "II".to_string()]
        );
        assert!(
            inspection
                .sequence_sha1
                .as_ref()
                .map(|v| !v.is_empty())
                .unwrap_or(false)
        );
        assert!(
            inspection
                .annotation_sha1
                .as_ref()
                .map(|v| !v.is_empty())
                .unwrap_or(false)
        );

        let second = catalog.prepare_genome_once("ToyGenome").unwrap();
        assert!(second.reused_existing);
        assert_eq!(second.cached_contig_count, 2);
        assert_eq!(second.cached_total_span_bp, 20);
        assert_eq!(second.cached_longest_contig.as_deref(), Some("chr1"));
        assert_eq!(second.cached_longest_contig_bp, Some(12));

        let seq = catalog
            .get_sequence_region("ToyGenome", "1", 3, 10)
            .unwrap();
        assert_eq!(seq, "GTACGTAC");

        let genes = catalog.list_gene_regions("ToyGenome", None).unwrap();
        assert_eq!(genes.len(), 1);
        assert_eq!(genes[0].chromosome, "chr1");
        assert_eq!(genes[0].start_1based, 1);
        assert_eq!(genes[0].end_1based, 12);
        assert_eq!(genes[0].strand, Some('+'));
        assert_eq!(genes[0].gene_id.as_deref(), Some("GENE1"));
        assert_eq!(genes[0].gene_name.as_deref(), Some("MYGENE"));
        assert_eq!(genes[0].biotype.as_deref(), Some("protein_coding"));
    }

    #[test]
    fn test_prepare_genome_reports_cache_summary_for_worm_like_lettered_contigs() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta_gz = root.join("celegans.fa.gz");
        let ann_gz = root.join("celegans.gtf.gz");
        write_gzip(
            &fasta_gz,
            ">I\nACGTACGTACGT\n>II\nTTTTGGGGCCCCAAAATTTT\n>X\nGATTACAGATTACAGATTACA\n>MtDNA\nATGCATGC\n",
        );
        write_gzip(
            &ann_gz,
            concat!(
                "X\tsrc\tgene\t3\t18\t.\t+\t.\tgene_id \"WBGene00000001\"; gene_name \"lin-4\"; gene_biotype \"ncRNA\";\n",
                "II\tsrc\tgene\t5\t16\t.\t-\t.\tgene_id \"WBGene00000002\"; gene_name \"unc-54\"; gene_biotype \"protein_coding\";\n"
            ),
        );

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let genome_id = "Caenorhabditis elegans WBcel235 Ensembl 115";
        let catalog_json = format!(
            r#"{{
  "{genome_id}": {{
    "description": "worm test genome",
    "sequence_remote": {},
    "annotations_remote": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(file_url(&fasta_gz)),
            serde_json::json!(file_url(&ann_gz)),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        let report = catalog.prepare_genome_once(genome_id).unwrap();
        assert_eq!(report.cached_contig_count, 4);
        assert_eq!(report.cached_total_span_bp, 61);
        assert_eq!(report.cached_longest_contig.as_deref(), Some("X"));
        assert_eq!(report.cached_longest_contig_bp, Some(21));
        assert_eq!(
            report.cached_contig_preview,
            vec![
                "X".to_string(),
                "II".to_string(),
                "I".to_string(),
                "MtDNA".to_string()
            ]
        );

        let seq = catalog.get_sequence_region(genome_id, "X", 5, 10).unwrap();
        assert_eq!(seq, "ACAGAT");
        let inspection = catalog
            .inspect_prepared_genome(genome_id, None)
            .unwrap()
            .expect("inspection should exist");
        assert_eq!(inspection.cached_contig_count, 4);
        assert_eq!(inspection.cached_total_span_bp, 61);
        assert_eq!(inspection.cached_longest_contig.as_deref(), Some("X"));
        assert_eq!(inspection.cached_longest_contig_bp, Some(21));
        let genes = catalog.list_gene_regions(genome_id, None).unwrap();
        assert!(genes.iter().any(|gene| gene.chromosome == "X"));
    }

    #[test]
    fn test_prepare_genome_reads_all_members_from_concatenated_gzip_sources() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta_gz = root.join("celegans_concat.fa.gz");
        let ann_gz = root.join("celegans_concat.gtf.gz");
        write_multi_member_gzip(
            &fasta_gz,
            &[
                ">I\nACGTACGTACGT\n",
                ">III\nTTTTCCCCAAAA\n",
                ">X\nGATTACA\n",
            ],
        );
        write_multi_member_gzip(
            &ann_gz,
            &[
                "III\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"WBGene00010001\"; gene_name \"abc-1\"; gene_biotype \"protein_coding\";\n",
            ],
        );

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let genome_id = "Caenorhabditis elegans concat test";
        let catalog_json = format!(
            r#"{{
  "{genome_id}": {{
    "description": "worm concatenated gzip test genome",
    "sequence_remote": {},
    "annotations_remote": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(file_url(&fasta_gz)),
            serde_json::json!(file_url(&ann_gz)),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        let report = catalog.prepare_genome_once(genome_id).unwrap();
        assert_eq!(report.cached_contig_count, 3);
        assert_eq!(report.cached_total_span_bp, 31);
        assert_eq!(
            report.cached_contig_preview,
            vec!["I".to_string(), "III".to_string(), "X".to_string()]
        );

        let seq = catalog.get_sequence_region(genome_id, "III", 3, 8).unwrap();
        assert_eq!(seq, "TTCCCC");
        let genes = catalog.list_gene_regions(genome_id, None).unwrap();
        assert!(genes.iter().any(|gene| gene.chromosome == "III"));
    }

    #[test]
    fn test_prepare_genome_rejects_annotation_contigs_missing_from_sequence_cache() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">I\nACGTACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "III\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"WBGene00020001\"; gene_name \"def-1\"; gene_biotype \"protein_coding\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let genome_id = "Synthetic mismatch genome";
        let catalog_json = format!(
            r#"{{
  "{genome_id}": {{
    "description": "synthetic mismatch genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        let err = catalog
            .prepare_genome_once(genome_id)
            .expect_err("mismatched annotation contigs should fail prepare");
        assert!(err.contains("annotation gene index"));
        assert!(err.contains("III"));
        assert!(err.contains("sequence.fa"));
        assert!(err.contains("sequence.fa.fai"));
    }

    #[test]
    fn prepared_transcript_index_rejects_genbank_xml_even_with_cached_sidecar() {
        use crate::engine::Engine;

        // Synthetic prepared files, recreated locally via the cache fixture helper.
        // A warm empty sidecar from an older preparation must not authorize an
        // inventory for a format without transcript-index support.
        let _lock = genbank_env_lock()
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        let _blastdbcmd =
            EnvVarGuard::set(BLASTDBCMD_ENV_BIN, "__gentle_missing_test_blastdbcmd__");
        for (extension, format) in [
            ("gb", "GenBank"),
            ("gbk", "GenBank"),
            ("gbff", "GenBank"),
            ("genbank", "GenBank"),
            ("xml", "XML"),
        ] {
            let td = tempdir().unwrap();
            let (install, _) = write_prepared_cache_install(td.path(), "ToyGenome");
            let manifest_path = install.join("manifest.json");
            let mut manifest = GenomeCatalog::load_manifest(&manifest_path).unwrap();
            let annotation = install.join(format!("annotation.{extension}"));
            fs::write(
                &annotation,
                if format == "XML" {
                    "<GBSet><GBSeq><GBSeq_locus>chr1</GBSeq_locus></GBSeq></GBSet>\n"
                } else {
                    "LOCUS       chr1\nFEATURES             Location/Qualifiers\n//\n"
                },
            )
            .unwrap();
            manifest.annotation_path = canonical_or_display(&annotation);
            GenomeCatalog::write_manifest(&manifest_path, &manifest).unwrap();
            let index = Path::new(manifest.transcript_index_path.as_ref().unwrap());
            assert!(load_transcript_index_file_cached(index).unwrap().is_empty());
            let before_manifest = fs::read(&manifest_path).unwrap();
            let before_index = fs::read(index).unwrap();
            let catalog = write_toy_prepare_catalog(
                td.path(),
                Path::new(&manifest.sequence_path),
                &annotation,
                td.path(),
            );
            let error = catalog
                .list_all_transcript_records("ToyGenome", None)
                .unwrap_err();
            assert_eq!(error.code, ErrorCode::Unsupported);
            assert_eq!(serde_json::to_value(&error).unwrap()["code"], "Unsupported");
            assert!(error.message.contains(format));
            assert!(error.message.contains("ToyGenome"));
            assert!(error.message.contains(&manifest.annotation_path));
            assert!(paths_refer_to_same_location(
                Path::new(&manifest.annotation_path),
                &annotation
            ));
            assert!(error.message.contains("not evidence of zero transcripts"));
            let interval_error = catalog
                .list_gene_transcript_records("ToyGenome", "chr1", 1, 8, None, None, None)
                .unwrap_err();
            assert!(interval_error.contains("Unsupported"));
            assert!(interval_error.contains(format));
            let inspection = catalog
                .inspect_prepared_genome("ToyGenome", None)
                .unwrap()
                .unwrap();
            assert!(!inspection.transcript_index_ready);
            assert!(inspection.sequence_present && inspection.annotation_present);
            assert_eq!(fs::read(&manifest_path).unwrap(), before_manifest);
            assert_eq!(fs::read(index).unwrap(), before_index);

            // Optional annotation enrichment must still allow sequence extraction,
            // with its existing explicit warning, instead of inventing transcripts.
            let mut engine = crate::engine::GentleEngine::new();
            let result = engine
                .apply(crate::engine::Operation::ExtractGenomeRegion {
                    genome_id: "ToyGenome".into(),
                    chromosome: "chr1".into(),
                    start_1based: 1,
                    end_1based: 8,
                    output_id: Some("extracted".into()),
                    annotation_scope: None,
                    max_annotation_features: None,
                    include_genomic_annotation: None,
                    catalog_path: Some(td.path().join("catalog.json").display().to_string()),
                    cache_dir: None,
                })
                .unwrap();
            assert_eq!(
                engine.state().sequences["extracted"].forward_bytes(),
                b"ACGTACGT"
            );
            assert!(
                result
                    .warnings
                    .iter()
                    .any(|warning| warning.contains("transcript/exon annotation")
                        && warning.contains("Unsupported"))
            );
        }
    }

    #[test]
    fn prepared_transcript_index_distinguishes_valid_empty_from_unavailable() {
        let td = tempdir().unwrap();
        let (install, _) = write_prepared_cache_install(td.path(), "ToyGenome");
        let annotation = install.join("annotation.gtf");
        let catalog = write_toy_prepare_catalog(
            td.path(),
            &install.join("sequence.fa"),
            &annotation,
            td.path(),
        );
        let records = catalog
            .list_all_transcript_records("ToyGenome", None)
            .unwrap();
        assert!(
            records.is_empty(),
            "a valid gene-only tabular index can be empty"
        );
        assert!(Arc::ptr_eq(
            &records,
            &catalog
                .list_all_transcript_records("ToyGenome", None)
                .unwrap()
        ));
        let index = install.join("transcripts.json");
        fs::remove_file(&index).unwrap();
        assert!(
            catalog
                .list_all_transcript_records("ToyGenome", None)
                .unwrap()
                .is_empty()
        );
        assert!(index.exists(), "missing tabular indexes still rebuild");
        fs::write(&index, "not JSON").unwrap();
        invalidate_transcript_index_cache(&index);
        let error = catalog
            .list_all_transcript_records("ToyGenome", None)
            .unwrap_err();
        assert_eq!(error.code, ErrorCode::InvalidInput);
        assert!(error.message.contains("index unavailable"));
        assert!(error.message.contains("Could not parse transcript index"));
        fs::remove_file(annotation).unwrap();
        let error = catalog
            .list_all_transcript_records("ToyGenome", None)
            .unwrap_err();
        assert!(error.message.contains("index unavailable"));
        assert!(error.message.contains("not prepared locally"));
    }

    #[test]
    fn prepared_transcript_index_rebuilds_gtf_and_gff_records() {
        // Hand-written equivalent GTF/GFF3 inputs, no downloaded annotation.
        for (extension, annotation_text) in [
            (
                "gtf",
                concat!(
                    "chr1\tsrc\ttranscript\t1\t8\t.\t+\t.\tgene_id \"G1\"; transcript_id \"TX1\";\n",
                    "chr1\tsrc\texon\t1\t8\t.\t+\t.\tgene_id \"G1\"; transcript_id \"TX1\";\n"
                ),
            ),
            (
                "gff3",
                concat!(
                    "##gff-version 3\n",
                    "chr1\tsrc\tmRNA\t1\t8\t.\t+\t.\tID=TX1;Parent=G1\n",
                    "chr1\tsrc\texon\t1\t8\t.\t+\t.\tID=E1;Parent=TX1\n"
                ),
            ),
        ] {
            let td = tempdir().unwrap();
            let (install, _) = write_prepared_cache_install(td.path(), "ToyGenome");
            let manifest_path = install.join("manifest.json");
            let mut manifest = GenomeCatalog::load_manifest(&manifest_path).unwrap();
            let annotation = install.join(format!("annotation.{extension}"));
            fs::write(&annotation, annotation_text).unwrap();
            manifest.annotation_path = canonical_or_display(&annotation);
            manifest.transcript_index_path = None;
            GenomeCatalog::write_manifest(&manifest_path, &manifest).unwrap();
            fs::remove_file(install.join("transcripts.json")).unwrap();
            let catalog = write_toy_prepare_catalog(
                td.path(),
                Path::new(&manifest.sequence_path),
                &annotation,
                td.path(),
            );
            let records = catalog
                .list_all_transcript_records("ToyGenome", None)
                .unwrap();
            assert_eq!(records.len(), 1);
            assert_eq!(records[0].transcript_id, "TX1");
            assert_eq!(records[0].exons_1based, [(1, 8)]);
            let interval = catalog
                .list_gene_transcript_records("ToyGenome", "chr1", 1, 8, None, None, None)
                .unwrap();
            assert_eq!(interval[0].transcript_id, records[0].transcript_id);
            assert_eq!(interval[0].exons_1based, records[0].exons_1based);
            assert!(
                GenomeCatalog::load_manifest(&manifest_path)
                    .unwrap()
                    .transcript_index_path
                    .is_some()
            );
        }
    }

    #[test]
    fn test_list_gene_transcript_records_from_gtf() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGTACGTACGTACGTACGT\n").unwrap();
        fs::write(
            &ann,
            concat!(
                "chr1\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
                "chr1\tsrc\ttranscript\t1\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\"; transcript_id \"TX1\";\n",
                "chr1\tsrc\texon\t1\t4\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\"; transcript_id \"TX1\"; exon_number \"1\";\n",
                "chr1\tsrc\tCDS\t2\t4\t.\t+\t0\tgene_id \"GENE1\"; gene_name \"MYGENE\"; transcript_id \"TX1\";\n",
                "chr1\tsrc\texon\t9\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\"; transcript_id \"TX1\"; exon_number \"2\";\n",
                "chr1\tsrc\tCDS\t9\t11\t.\t+\t2\tgene_id \"GENE1\"; gene_name \"MYGENE\"; transcript_id \"TX1\";\n",
                "chr1\tsrc\ttranscript\t2\t10\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\"; transcript_id \"TX2\";\n",
                "chr1\tsrc\texon\t2\t10\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\"; transcript_id \"TX2\"; exon_number \"1\";\n",
                "chr1\tsrc\tCDS\t3\t9\t.\t+\t0\tgene_id \"GENE1\"; gene_name \"MYGENE\"; transcript_id \"TX2\";\n",
                "chr1\tsrc\tgene\t14\t18\t.\t+\t.\tgene_id \"GENE2\"; gene_name \"OTHER\";\n",
            ),
        )
        .unwrap();
        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyGenome").unwrap();
        let manifest =
            GenomeCatalog::load_manifest(&cache_dir.join("toygenome").join("manifest.json"))
                .unwrap();
        let transcript_index_path = manifest
            .transcript_index_path
            .as_ref()
            .map(PathBuf::from)
            .expect("expected transcript index path in manifest");
        assert!(transcript_index_path.exists());
        let inspection = catalog
            .inspect_prepared_genome("ToyGenome", None)
            .unwrap()
            .expect("expected inspection");
        assert!(inspection.transcript_index_ready);

        let records = catalog
            .list_gene_transcript_records(
                "ToyGenome",
                "chr1",
                1,
                12,
                Some("GENE1"),
                Some("MYGENE"),
                None,
            )
            .unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].transcript_id, "TX1");
        assert_eq!(records[0].exons_1based, vec![(1, 4), (9, 12)]);
        assert_eq!(records[0].cds_1based, vec![(2, 4), (9, 11)]);
        assert_eq!(records[1].transcript_id, "TX2");
        assert_eq!(records[1].exons_1based, vec![(2, 10)]);
        assert_eq!(records[1].cds_1based, vec![(3, 9)]);
    }

    #[test]
    fn test_ncbi_gff_children_before_mrna_keep_parent_gene_identity() {
        // Synthetic NCBI-style relationships; record order must not change identity.
        let td = tempdir().unwrap();
        let annotation = td.path().join("child-first.gff3");
        let parent =
            "chr1\tsrc\tmRNA\t1\t20\t.\t+\t.\tID=rna-A;Parent=gene-42;Name=NM_SYN.1;gene=SYN\n";
        let exon = "chr1\tsrc\texon\t1\t20\t.\t+\t.\tID=exon-A;Parent=rna-A;gene=SYN\n";
        for lines in [[parent, exon], [exon, parent]] {
            fs::write(&annotation, lines.concat()).unwrap();
            let records =
                parse_tabular_annotation_transcript_records_with_progress(&annotation, |_, _| true)
                    .unwrap();
            assert_eq!(records.len(), 1);
            assert_eq!(records[0].transcript_id, "NM_SYN.1");
            assert_eq!(records[0].gene_id.as_deref(), Some("gene-42"));
            assert_eq!(records[0].gene_name.as_deref(), Some("SYN"));
        }
    }

    #[test]
    fn test_gff_shared_children_join_each_parent_without_phantom_transcripts() {
        // Hand-crafted GFF3 shared exon/CDS rows, with transcript accessions
        // intentionally different from the relationship IDs and child IDs.
        let td = tempdir().unwrap();
        let annotation = td.path().join("shared.gff3");
        let parents = concat!(
            "chr1\tsrc\tmRNA\t1\t20\t.\t-\t.\tID=rna-A;Parent=gene-42;Name=NM_A.1;gene=SYN\n",
            "chr1\tsrc\tmRNA\t1\t20\t.\t-\t.\tID=rna-B;Parent=gene-42;Name=NM_B.1;gene=SYN\n",
        );
        let children = concat!(
            "chr1\tsrc\texon\t1\t5\t.\t-\t.\tID=exon-shared-1;Parent=rna-A,rna-B;gene=SYN\n",
            "chr1\tsrc\texon\t12\t20\t.\t-\t.\tID=exon-shared-2;Parent=rna-A,rna-B;gene=SYN\n",
            "chr1\tsrc\tCDS\t12\t18\t.\t-\t0\tID=cds-shared;Parent=rna-A,rna-B;gene=SYN\n",
        );
        for lines in [[parents, children], [children, parents]] {
            fs::write(&annotation, lines.concat()).unwrap();
            let records =
                parse_tabular_annotation_transcript_records_with_progress(&annotation, |_, _| true)
                    .unwrap();
            assert_eq!(records.len(), 2, "Parent lists are not transcript IDs");
            for (record, id) in records.iter().zip(["NM_A.1", "NM_B.1"]) {
                assert_eq!(record.transcript_id, id);
                assert_eq!(record.gene_id.as_deref(), Some("gene-42"));
                assert_eq!(record.exons_1based, vec![(1, 5), (12, 20)]);
                assert_eq!(record.cds_1based, vec![(12, 18)]);
                assert_eq!(record.strand, Some('-'));
            }
        }
    }

    #[test]
    fn test_ncbi_gff_child_ids_do_not_replace_missing_transcript_or_gene_metadata() {
        // Synthetic partial annotation: the parent mRNA row is unavailable.
        let td = tempdir().unwrap();
        let annotation = td.path().join("children-only.gff3");
        fs::write(
            &annotation,
            concat!(
                "chr1\tsrc\texon\t1\t5\t.\t+\t.\tID=exon-A;Name=child-name;Parent=rna-A;Dbxref=GeneID:42\n",
                "chr1\tsrc\texon\t12\t20\t.\t+\t.\tID=exon-B;Parent=rna-A;Dbxref=GeneID:42\n",
                "chr1\tsrc\texon\t1\t5\t.\t+\t.\tID=exon-C;Parent=rna-C\n",
            ),
        )
        .unwrap();
        let records =
            parse_tabular_annotation_transcript_records_with_progress(&annotation, |_, _| true)
                .unwrap();
        assert_eq!(records.len(), 2);
        let record = records
            .iter()
            .find(|record| record.transcript_id == "rna-A")
            .unwrap();
        assert_eq!(record.gene_id.as_deref(), Some("42"));
        assert!(record.gene_name.is_none());
        assert_eq!(record.exons_1based, vec![(1, 5), (12, 20)]);
        let unknown = records
            .iter()
            .find(|record| record.transcript_id == "rna-C")
            .unwrap();
        assert!(unknown.gene_id.is_none());
        assert!(unknown.gene_name.is_none());
    }

    #[test]
    fn test_ncbi_gff_repeated_accession_alignments_remain_distinct_on_same_sequence() {
        // Hand-crafted NCBI-style alternative alignments, not biological evidence.
        let td = tempdir().unwrap();
        let annotation = td.path().join("repeated.gff3");
        fs::write(
            &annotation,
            concat!(
                "chr1\tsrc\tmRNA\t1\t10\t.\t+\t.\tID=rna-A;Parent=gene-SYN;Name=NM_SYN.1;gene=SYN\n",
                "chr1\tsrc\texon\t2\t8\t.\t+\t.\tParent=rna-A\n",
                "chr1\tsrc\tmRNA\t31\t40\t.\t+\t.\tID=rna-A-2;Parent=gene-SYN;Name=NM_SYN.1;gene=SYN\n",
                "chr1\tsrc\texon\t32\t38\t.\t+\t.\tParent=rna-A-2\n",
            ),
        )
        .unwrap();
        let records =
            parse_tabular_annotation_transcript_records_with_progress(&annotation, |_, _| true)
                .unwrap();
        assert_eq!(records.len(), 2);
        for record in &records {
            assert_eq!(record.transcript_id, "NM_SYN.1");
            assert_eq!(record.gene_id.as_deref(), Some("gene-SYN"));
            assert_eq!(record.gene_name.as_deref(), Some("SYN"));
        }
        assert_eq!(records[0].exons_1based, vec![(2, 8)]);
        assert_eq!(records[1].exons_1based, vec![(32, 38)]);
    }

    #[test]
    fn test_ncbi_gff_transcript_uses_gene_symbol_not_transcript_name() {
        // Synthetic NCBI-style fixture: CD44-like fields plus a fictitious
        // alternate-sequence alignment. It is recreated here for parser tests.
        let td = tempdir().unwrap();
        let annotation = td.path().join("ncbi.gff");
        fs::write(
            &annotation,
            concat!(
                "##gff-version 3\n",
                "NC_000011.10\tBestRefSeq\tmRNA\t35139171\t35232402\t.\t+\t.\tID=rna-NM_001440324.1;Parent=gene-CD44;Dbxref=GeneID:960,GenBank:NM_001440324.1;Name=NM_001440324.1;gene=CD44;transcript_id=NM_001440324.1\n",
                "NC_000011.10\tBestRefSeq\texon\t35139171\t35139370\t.\t+\t.\tID=exon-NM_001440324.1-1;Parent=rna-NM_001440324.1;Dbxref=GeneID:960,GenBank:NM_001440324.1;gene=CD44;transcript_id=NM_001440324.1\n",
                "NC_000011.10\tBestRefSeq\tCDS\t35139200\t35139300\t.\t+\t0\tID=cds-NP_TEST.1;Parent=rna-NM_001440324.1;Dbxref=GeneID:960,GenBank:NP_TEST.1;gene=CD44\n",
                "NW_999999999.1\tBestRefSeq\tmRNA\t1\t150\t.\t+\t.\tID=rna-NM_001440324.1-2;Parent=gene-CD44-2;Dbxref=GeneID:960,GenBank:NM_001440324.1;Name=NM_001440324.1;gene=CD44;transcript_id=NM_001440324.1\n",
                "NW_999999999.1\tBestRefSeq\texon\t1\t150\t.\t+\t.\tID=exon-NM_001440324.1-2-1;Parent=rna-NM_001440324.1-2;Dbxref=GeneID:960,GenBank:NM_001440324.1;gene=CD44;transcript_id=NM_001440324.1\n",
            ),
        )
        .unwrap();

        let records = parse_tabular_annotation_transcript_records_with_progress(
            &annotation,
            |_done, _total| true,
        )
        .unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].transcript_id, "NM_001440324.1");
        assert_eq!(records[0].gene_id.as_deref(), Some("gene-CD44"));
        assert_eq!(records[0].gene_name.as_deref(), Some("CD44"));
        assert_eq!(records[0].exons_1based, vec![(35139171, 35139370)]);
        assert_eq!(records[0].cds_1based, vec![(35139200, 35139300)]);
        assert_eq!(records[1].chromosome, "NW_999999999.1");
        assert_eq!(records[1].transcript_id, "NM_001440324.1");
        assert_eq!(records[1].exons_1based, vec![(1, 150)]);
    }

    #[test]
    fn test_list_gene_transcript_records_rebuilds_missing_transcript_index_on_demand() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGTACGTACGTACGTACGT\n").unwrap();
        fs::write(
            &ann,
            concat!(
                "chr1\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
                "chr1\tsrc\ttranscript\t1\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\"; transcript_id \"TX1\";\n",
                "chr1\tsrc\texon\t1\t4\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\"; transcript_id \"TX1\"; exon_number \"1\";\n",
                "chr1\tsrc\texon\t9\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\"; transcript_id \"TX1\"; exon_number \"2\";\n",
            ),
        )
        .unwrap();
        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyGenome").unwrap();

        let manifest_path = cache_dir.join("toygenome").join("manifest.json");
        let mut manifest = GenomeCatalog::load_manifest(&manifest_path).unwrap();
        let transcript_index_path = manifest
            .transcript_index_path
            .as_ref()
            .map(PathBuf::from)
            .expect("expected transcript index path in manifest");
        fs::remove_file(&transcript_index_path).unwrap();
        manifest.transcript_index_path = None;
        GenomeCatalog::write_manifest(&manifest_path, &manifest).unwrap();

        let records = catalog
            .list_gene_transcript_records(
                "ToyGenome",
                "chr1",
                1,
                12,
                Some("GENE1"),
                Some("MYGENE"),
                None,
            )
            .unwrap();
        assert_eq!(records.len(), 1);
        assert!(transcript_index_path.exists());
        let updated_manifest = GenomeCatalog::load_manifest(&manifest_path).unwrap();
        assert!(updated_manifest.transcript_index_path.is_some());
    }

    #[test]
    fn test_get_sequence_region_missing_contig_reports_aliases_and_available_contigs() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGTACGT\n>chrM\nTTTT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"GENE1\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyGenome").unwrap();

        let err = catalog
            .get_sequence_region("ToyGenome", "17", 1, 4)
            .expect_err("missing contig should fail");
        assert!(err.contains("Chromosome/contig '17' not found in genome 'ToyGenome'"));
        assert!(err.contains("Tried aliases:"));
        assert!(err.contains("chr17"));
        assert!(err.contains("Available contigs"));
        assert!(err.contains("chr1"));
        assert!(err.contains("PrepareGenome"));
        assert!(err.contains("Prepared sequence='"));
        assert!(err.contains("FASTA index='"));
    }

    #[test]
    fn test_get_sequence_region_missing_contig_reports_suggestions_for_accession_style_names() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">NC_000017.11\nACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "17\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"GENE1\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyGenome").unwrap();

        let err = catalog
            .get_sequence_region("ToyGenome", "17", 1, 4)
            .expect_err("missing contig should fail");
        assert!(err.contains("Suggested matching contigs"));
        assert!(err.contains("NC_000017.11"));
    }

    #[test]
    fn test_chromosome_names_match_accepts_accession_style_numeric_aliases() {
        assert!(chromosome_names_match("17", "NC_000017.11"));
        assert!(chromosome_names_match("chr17", "NC_000017.11"));
        assert!(!chromosome_names_match("17", "NC_000018.11"));
        assert!(!chromosome_names_match("1", "NC_000016.10"));
    }

    #[test]
    fn test_chromosome_names_match_accepts_human_sex_and_mito_accessions() {
        assert!(chromosome_names_match("X", "NC_000023.11"));
        assert!(chromosome_names_match("chrY", "NC_000024.10"));
        assert!(chromosome_names_match("MT", "NC_012920.1"));
        assert!(chromosome_names_match("chrM", "NC_012920.1"));
    }

    #[test]
    fn test_get_sequence_region_accepts_refseq_accession_alias_for_numeric_contig_names() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">16\nACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "16\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"GENE1\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyGenome").unwrap();

        let slice = catalog
            .get_sequence_region("ToyGenome", "NC_000016.10", 1, 4)
            .expect("sequence region by accession alias");
        assert_eq!(slice, "ACGT");
    }

    #[test]
    fn test_get_sequence_region_missing_contig_does_not_suggest_shorter_numeric_prefix() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">1\nACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"GENE1\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyGenome").unwrap();

        let err = catalog
            .get_sequence_region("ToyGenome", "17", 1, 4)
            .expect_err("missing contig should fail");
        assert!(err.contains("Available contigs (1): 1"));
        assert!(!err.contains("Suggested matching contigs"));
    }

    #[test]
    fn test_list_chromosome_lengths_reads_prepared_fasta_index() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGTACGT\n>chrM\nTTTT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"GENE1\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyGenome").unwrap();

        let chromosomes = catalog.list_chromosome_lengths("ToyGenome", None).unwrap();
        assert_eq!(chromosomes.len(), 2);
        assert_eq!(chromosomes[0].chromosome, "chr1");
        assert_eq!(chromosomes[0].length_bp, 8);
        assert_eq!(chromosomes[1].chromosome, "chrM");
        assert_eq!(chromosomes[1].length_bp, 4);
    }

    #[test]
    fn test_prepare_fails_when_annotation_source_missing() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta_gz = root.join("toy.fa.gz");
        write_gzip(&fasta_gz, ">chr1\nACGT\n");

        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_remote": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(file_url(&fasta_gz)),
            serde_json::json!(root.join("cache"))
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let err = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap_err();
        assert!(err.contains("annotation"));
    }

    #[test]
    fn test_prepare_fails_fast_when_annotation_path_is_invalid_before_sequence_download() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta_gz = root.join("toy.fa.gz");
        write_gzip(&fasta_gz, ">chr1\nACGT\nACGT\n");

        let cache_dir = root.join("cache");
        let missing_annotation = root.join("missing_annotation.gtf");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_remote": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(file_url(&fasta_gz)),
            serde_json::json!(missing_annotation),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();

        let mut first_phases: Vec<String> = vec![];
        let first_err = catalog
            .prepare_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                first_phases.push(progress.phase);
                true
            })
            .unwrap_err();
        assert!(first_err.contains("missing_annotation.gtf"));
        assert!(
            !first_phases
                .iter()
                .any(|phase| phase == "download_sequence")
        );
        assert!(first_phases.is_empty());

        let sequence_path = cache_dir.join("toygenome").join("sequence.fa");
        assert!(!sequence_path.exists());

        let mut second_phases: Vec<String> = vec![];
        let second_err = catalog
            .prepare_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                second_phases.push(progress.phase);
                true
            })
            .unwrap_err();
        assert!(second_err.contains("missing_annotation.gtf"));
        assert!(
            !second_phases
                .iter()
                .any(|phase| phase == "download_sequence")
        );
        assert!(second_phases.is_empty());
    }

    #[test]
    fn test_prepare_second_run_reuses_sequence_and_annotation_without_redownload() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGT\nACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );

        let mut first_phases: Vec<String> = vec![];
        let first = catalog
            .prepare_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                first_phases.push(progress.phase);
                true
            })
            .unwrap();
        assert!(!first.reused_existing);
        assert!(
            first_phases
                .iter()
                .any(|phase| phase == "download_sequence")
        );
        assert!(
            first_phases
                .iter()
                .any(|phase| phase == "download_annotation")
        );

        let mut second_phases: Vec<String> = vec![];
        let second = catalog
            .prepare_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                second_phases.push(progress.phase);
                true
            })
            .unwrap();
        assert!(second.reused_existing);
        assert!(
            !second_phases
                .iter()
                .any(|phase| phase == "download_sequence")
        );
        assert!(
            !second_phases
                .iter()
                .any(|phase| phase == "download_annotation")
        );
        assert!(second_phases.iter().any(|phase| phase == "index_blast"));
        assert!(second_phases.iter().any(|phase| phase == "ready"));
    }

    #[test]
    fn test_prepare_plan_fresh_install_orders_download_and_index_steps() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        let cache_dir = root.join("cache");
        fs::write(&fasta, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .unwrap();
        let catalog = write_toy_prepare_catalog(root, &fasta, &ann, &cache_dir);

        let plan = catalog.prepare_genome_plan("ToyGenome", None).unwrap();

        assert_eq!(
            plan.steps
                .iter()
                .map(|step| step.step_id)
                .collect::<Vec<_>>(),
            vec![
                PrepareGenomeStepId::Sequence,
                PrepareGenomeStepId::Annotation,
                PrepareGenomeStepId::FastaIndex,
                PrepareGenomeStepId::GeneIndex,
                PrepareGenomeStepId::TranscriptIndex,
                PrepareGenomeStepId::BlastIndex,
            ]
        );
        assert!(plan.steps[0].operation_summary.contains("Download"));
        assert!(plan.steps[1].operation_summary.contains("Download"));
    }

    #[test]
    fn test_prepare_plan_marks_reuse_steps_from_existing_manifest() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        let cache_dir = root.join("cache");
        fs::write(&fasta, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .unwrap();
        let catalog = write_toy_prepare_catalog(root, &fasta, &ann, &cache_dir);
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyGenome").unwrap();

        let plan = catalog.prepare_genome_plan("ToyGenome", None).unwrap();

        assert!(plan.steps[0].operation_summary.contains("Reuse"));
        assert!(plan.steps[1].operation_summary.contains("Reuse"));
        assert!(plan.steps[2].operation_summary.contains("Reuse"));
        assert!(plan.steps[3].operation_summary.contains("Reuse"));
    }

    #[test]
    fn test_reindex_plan_includes_reset_and_excludes_download_steps() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        let cache_dir = root.join("cache");
        fs::write(&fasta, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .unwrap();
        let catalog = write_toy_prepare_catalog(root, &fasta, &ann, &cache_dir);
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyGenome").unwrap();

        let plan = catalog.reindex_genome_plan("ToyGenome", None).unwrap();

        assert_eq!(plan.steps[0].step_id, PrepareGenomeStepId::ResetIndexes);
        assert!(
            !plan
                .steps
                .iter()
                .any(|step| step.operation_summary.contains("Download"))
        );
    }

    #[test]
    fn test_refresh_plan_forces_download_steps() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        let cache_dir = root.join("cache");
        fs::write(&fasta, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .unwrap();
        let catalog = write_toy_prepare_catalog(root, &fasta, &ann, &cache_dir);
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyGenome").unwrap();

        let plan = catalog.reinstall_genome_plan("ToyGenome", None).unwrap();

        assert!(plan.steps[0].operation_summary.contains("Download"));
        assert!(plan.steps[1].operation_summary.contains("Download"));
        assert!(
            !plan
                .steps
                .iter()
                .any(|step| step.operation_summary.contains("Reuse"))
        );
    }

    #[test]
    fn test_prepare_progress_reports_stable_step_ids() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        let cache_dir = root.join("cache");
        fs::write(&fasta, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .unwrap();
        let catalog = write_toy_prepare_catalog(root, &fasta, &ann, &cache_dir);
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );

        let mut rows: Vec<(String, Option<PrepareGenomeStepId>, Option<String>)> = vec![];
        catalog
            .prepare_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                rows.push((progress.phase, progress.step_id, progress.step_label));
                true
            })
            .unwrap();

        assert!(rows.iter().any(|(phase, step_id, _)| {
            phase == "download_sequence" && *step_id == Some(PrepareGenomeStepId::Sequence)
        }));
        assert!(rows.iter().any(|(phase, step_id, _)| {
            phase == "download_annotation" && *step_id == Some(PrepareGenomeStepId::Annotation)
        }));
        assert!(rows.iter().any(|(phase, step_id, _)| {
            phase == "index_fasta" && *step_id == Some(PrepareGenomeStepId::FastaIndex)
        }));
        assert!(rows.iter().any(|(phase, step_id, label)| {
            phase == "index_genes"
                && *step_id == Some(PrepareGenomeStepId::GeneIndex)
                && label.as_deref() == Some("Gene Index")
        }));
        assert!(rows.iter().any(|(phase, step_id, label)| {
            phase == "index_transcripts"
                && *step_id == Some(PrepareGenomeStepId::TranscriptIndex)
                && label.as_deref() == Some("Transcript Index")
        }));
        assert!(rows.iter().any(|(phase, step_id, _)| {
            phase == "index_blast" && *step_id == Some(PrepareGenomeStepId::BlastIndex)
        }));
        assert!(
            rows.iter()
                .any(|(phase, step_id, _)| phase == "ready" && step_id.is_none())
        );
    }

    #[test]
    fn test_prepare_existing_manifest_reports_checksum_verification_phase() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        let cache_dir = root.join("cache");
        fs::write(&fasta, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .unwrap();
        let catalog = write_toy_prepare_catalog(root, &fasta, &ann, &cache_dir);
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );

        catalog.prepare_genome_once("ToyGenome").unwrap();

        let mut rows: Vec<(String, Option<PrepareGenomeStepId>)> = vec![];
        catalog
            .prepare_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                rows.push((progress.phase, progress.step_id));
                true
            })
            .unwrap();

        assert_eq!(
            rows.first().map(|(phase, _)| phase.as_str()),
            Some("verify_checksums")
        );
        assert_eq!(rows.first().and_then(|(_, step_id)| *step_id), None);
    }

    #[test]
    fn test_prepare_rebuilds_cache_when_catalog_sources_change() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta_a = root.join("toy_a.fa");
        let ann_a = root.join("toy_a.gtf");
        fs::write(&fasta_a, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &ann_a,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"GENE1\";\n",
        )
        .unwrap();

        let fasta_b = root.join("toy_b.fa");
        let ann_b = root.join("toy_b.gtf");
        fs::write(&fasta_b, ">chr1\nTTTTGGGG\n").unwrap();
        fs::write(
            &ann_b,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE2\"; gene_name \"GENE2\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_a_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta_a),
            serde_json::json!(ann_a),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_a_json).unwrap();
        let catalog_a = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        let first = catalog_a.prepare_genome_once("ToyGenome").unwrap();
        assert!(!first.reused_existing);

        let catalog_b_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta_b),
            serde_json::json!(ann_b),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_b_json).unwrap();
        let catalog_b = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();

        let mut second_phases: Vec<String> = vec![];
        let second = catalog_b
            .prepare_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                second_phases.push(progress.phase);
                true
            })
            .unwrap();
        assert!(!second.reused_existing);
        assert!(
            second_phases
                .iter()
                .any(|phase| phase == "download_sequence")
        );
        assert!(
            second_phases
                .iter()
                .any(|phase| phase == "download_annotation")
        );

        let installed_sequence =
            fs::read_to_string(cache_dir.join("toygenome").join("sequence.fa"))
                .expect("installed sequence");
        assert!(installed_sequence.contains("TTTTGGGG"));
        let installed_annotation =
            fs::read_to_string(cache_dir.join("toygenome").join("annotation.gtf"))
                .expect("installed annotation");
        assert!(installed_annotation.contains("GENE2"));
    }

    #[test]
    fn test_prepare_first_run_reuses_existing_annotation_and_gene_index_in_install_dir() {
        let td = tempdir().unwrap();
        let root = td.path();

        let source_fasta = root.join("source.fa");
        let source_ann = root.join("source.gtf");
        fs::write(&source_fasta, ">chr1\nACGT\nACGT\n").unwrap();
        fs::write(
            &source_ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let install_dir = cache_dir.join("toygenome");
        fs::create_dir_all(&install_dir).unwrap();
        fs::copy(&source_fasta, install_dir.join("sequence.fa")).unwrap();
        fs::copy(&source_ann, install_dir.join("annotation.gtf")).unwrap();
        fs::write(install_dir.join("genes.json"), "[]").unwrap();
        fs::write(install_dir.join("transcripts.json"), "[]").unwrap();

        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(source_fasta),
            serde_json::json!(source_ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );

        let mut phases: Vec<String> = vec![];
        let report = catalog
            .prepare_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                phases.push(progress.phase);
                true
            })
            .unwrap();
        assert!(!report.reused_existing);
        assert!(phases.iter().any(|phase| phase == "reuse_sequence"));
        assert!(phases.iter().any(|phase| phase == "reuse_annotation"));
        assert!(phases.iter().any(|phase| phase == "reuse_gene_index"));
        assert!(phases.iter().any(|phase| phase == "reuse_transcript_index"));
        assert!(!phases.iter().any(|phase| phase == "download_sequence"));
        assert!(!phases.iter().any(|phase| phase == "download_annotation"));
        assert!(!phases.iter().any(|phase| phase == "index_genes"));
        assert!(!phases.iter().any(|phase| phase == "index_transcripts"));
        assert!(
            report.annotation_parse_report.is_none(),
            "existing gene index should avoid reparsing annotation"
        );
    }

    #[test]
    fn test_reinstall_replaces_stale_install_dir_contents_from_sources() {
        let td = tempdir().unwrap();
        let root = td.path();

        let source_fasta = root.join("source.fa");
        let source_ann = root.join("source.gtf");
        fs::write(&source_fasta, ">chr1\nACGTACGT\n>chr17\nTTTTCCCC\n").unwrap();
        fs::write(
            &source_ann,
            concat!(
                "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
                "chr17\tsrc\tgene\t1\t8\t.\t-\t.\tgene_id \"GENE17\"; gene_name \"SEVENTEEN\";\n"
            ),
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let install_dir = cache_dir.join("toygenome");
        let blast_dir = install_dir.join("blastdb");
        fs::create_dir_all(&blast_dir).unwrap();
        fs::write(install_dir.join("sequence.fa"), ">chr1\nAAAA\n").unwrap();
        fs::write(
            install_dir.join("annotation.gtf"),
            "chr1\tsrc\tgene\t1\t4\t.\t+\t.\tgene_id \"STALE\"; gene_name \"STALE\";\n",
        )
        .unwrap();
        fs::write(install_dir.join("genes.json"), "[]").unwrap();
        fs::write(blast_dir.join("genome.nhr"), "stale").unwrap();
        fs::write(blast_dir.join("genome.nin"), "stale").unwrap();
        fs::write(blast_dir.join("genome.nsq"), "stale").unwrap();

        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(source_fasta),
            serde_json::json!(source_ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );

        let mut phases: Vec<String> = vec![];
        let report = catalog
            .reinstall_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                phases.push(progress.phase);
                true
            })
            .unwrap();

        assert!(!report.reused_existing);
        assert!(phases.iter().any(|phase| phase == "download_sequence"));
        assert!(phases.iter().any(|phase| phase == "download_annotation"));
        assert!(phases.iter().any(|phase| phase == "index_genes"));
        assert!(phases.iter().any(|phase| phase == "index_transcripts"));
        assert!(!phases.iter().any(|phase| phase == "reuse_sequence"));
        assert!(!phases.iter().any(|phase| phase == "reuse_annotation"));
        assert!(!phases.iter().any(|phase| phase == "reuse_gene_index"));
        assert!(!phases.iter().any(|phase| phase == "reuse_transcript_index"));

        let chr17 = catalog
            .get_sequence_region_with_cache("ToyGenome", "17", 1, 4, None)
            .expect("chr17 should be available after reinstall");
        assert_eq!(chr17, "TTTT");

        assert!(!blast_dir.join("genome.nhr").exists());
        let installed_annotation =
            fs::read_to_string(cache_dir.join("toygenome").join("annotation.gtf"))
                .expect("installed annotation");
        assert!(installed_annotation.contains("GENE17"));
    }

    #[test]
    fn test_reindex_reuses_cached_files_without_redownloading_sources() {
        let td = tempdir().unwrap();
        let root = td.path();

        let source_fasta = root.join("source.fa");
        let source_ann = root.join("source.gtf");
        fs::write(&source_fasta, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &source_ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(source_fasta),
            serde_json::json!(source_ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );

        let first = catalog.prepare_genome_once("ToyGenome").unwrap();
        assert!(!first.reused_existing);
        assert_eq!(
            catalog
                .get_sequence_region("ToyGenome", "chr1", 1, 4)
                .unwrap(),
            "ACGT"
        );

        fs::write(&source_fasta, ">chr1\nTTTTTTTT\n>chr17\nCCCCAAAA\n").unwrap();
        fs::write(
            &source_ann,
            concat!(
                "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1B\"; gene_name \"ONE_B\";\n",
                "chr17\tsrc\tgene\t1\t8\t.\t-\t.\tgene_id \"GENE17\"; gene_name \"SEVENTEEN\";\n"
            ),
        )
        .unwrap();

        let mut phases: Vec<String> = vec![];
        let report = catalog
            .reindex_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                phases.push(progress.phase);
                true
            })
            .unwrap();
        assert!(report.reused_existing);
        assert!(phases.iter().any(|phase| phase == "reset_indexes"));
        assert!(phases.iter().any(|phase| phase == "reuse_sequence"));
        assert!(phases.iter().any(|phase| phase == "reuse_annotation"));
        assert!(phases.iter().any(|phase| phase == "index_fasta"));
        assert!(phases.iter().any(|phase| phase == "index_genes"));
        assert!(phases.iter().any(|phase| phase == "index_transcripts"));
        assert!(!phases.iter().any(|phase| phase == "download_sequence"));
        assert!(!phases.iter().any(|phase| phase == "download_annotation"));
        assert!(!phases.iter().any(|phase| phase == "reuse_gene_index"));
        assert!(!phases.iter().any(|phase| phase == "reuse_transcript_index"));

        assert_eq!(
            catalog
                .get_sequence_region("ToyGenome", "chr1", 1, 4)
                .unwrap(),
            "ACGT"
        );
        assert!(
            catalog
                .get_sequence_region("ToyGenome", "chr17", 1, 4)
                .is_err(),
            "reindex should not have pulled in the changed source FASTA"
        );
        let genes = catalog.list_gene_regions("ToyGenome", None).unwrap();
        assert_eq!(genes.len(), 1);
        assert_eq!(genes[0].gene_id.as_deref(), Some("GENE1"));
    }

    #[test]
    fn test_reindex_keeps_cached_files_even_when_catalog_sources_drift() {
        let td = tempdir().unwrap();
        let root = td.path();

        let source_fasta_v1 = root.join("source_v1.fa");
        let source_ann_v1 = root.join("source_v1.gtf");
        fs::write(&source_fasta_v1, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &source_ann_v1,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path_v1 = root.join("catalog_v1.json");
        let catalog_json_v1 = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(source_fasta_v1),
            serde_json::json!(source_ann_v1),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path_v1, catalog_json_v1).unwrap();
        let catalog_v1 = GenomeCatalog::from_json_file(&catalog_path_v1.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );

        let first = catalog_v1.prepare_genome_once("ToyGenome").unwrap();
        assert!(!first.reused_existing);
        assert_eq!(
            catalog_v1
                .get_sequence_region("ToyGenome", "chr1", 1, 4)
                .unwrap(),
            "ACGT"
        );

        let source_fasta_v2 = root.join("source_v2.fa");
        let source_ann_v2 = root.join("source_v2.gtf");
        fs::write(&source_fasta_v2, ">chr1\nTTTTTTTT\n>chr17\nCCCCAAAA\n").unwrap();
        fs::write(
            &source_ann_v2,
            concat!(
                "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1B\"; gene_name \"ONE_B\";\n",
                "chr17\tsrc\tgene\t1\t8\t.\t-\t.\tgene_id \"GENE17\"; gene_name \"SEVENTEEN\";\n"
            ),
        )
        .unwrap();

        let catalog_path_v2 = root.join("catalog_v2.json");
        let catalog_json_v2 = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(source_fasta_v2),
            serde_json::json!(source_ann_v2),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path_v2, catalog_json_v2).unwrap();
        let catalog_v2 = GenomeCatalog::from_json_file(&catalog_path_v2.to_string_lossy()).unwrap();

        let mut phases: Vec<String> = vec![];
        let report = catalog_v2
            .reindex_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                phases.push(progress.phase);
                true
            })
            .unwrap();
        assert!(report.reused_existing);
        assert!(phases.iter().any(|phase| phase == "reset_indexes"));
        assert!(phases.iter().any(|phase| phase == "reuse_sequence"));
        assert!(phases.iter().any(|phase| phase == "reuse_annotation"));
        assert!(!phases.iter().any(|phase| phase == "download_sequence"));
        assert!(!phases.iter().any(|phase| phase == "download_annotation"));
        assert!(
            report
                .sequence_source
                .as_deref()
                .is_some_and(|source| source.ends_with("source_v1.fa")),
            "report sequence source should preserve the cached-source provenance: {:?}",
            report.sequence_source
        );
        assert!(
            report
                .annotation_source
                .as_deref()
                .is_some_and(|source| source.ends_with("source_v1.gtf")),
            "report annotation source should preserve the cached-source provenance: {:?}",
            report.annotation_source
        );
        assert!(report.warnings.iter().any(|warning| {
            warning.contains(
                "reindex used the cached local files without deleting or re-downloading them",
            )
        }));

        assert_eq!(
            catalog_v2
                .get_sequence_region("ToyGenome", "chr1", 1, 4)
                .unwrap(),
            "ACGT"
        );
        assert!(
            catalog_v2
                .get_sequence_region("ToyGenome", "chr17", 1, 4)
                .is_err(),
            "reindex should keep using the cached local files when the catalog sources drift"
        );
        let genes = catalog_v2.list_gene_regions("ToyGenome", None).unwrap();
        assert_eq!(genes.len(), 1);
        assert_eq!(genes[0].gene_id.as_deref(), Some("GENE1"));
    }

    #[test]
    fn test_prepare_genome_progress_callback_can_cancel() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGT\nACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();

        let err = catalog
            .prepare_genome_once_with_progress("ToyGenome", None, &mut |_progress| false)
            .unwrap_err();
        assert!(is_prepare_cancelled_error(&err));
    }

    #[test]
    fn test_prepare_activity_status_is_visible_during_progress_and_persists_cancelled_state() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGT\nACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();

        let mut during_progress_status: Option<PrepareGenomeActivityStatus> = None;
        let err = catalog
            .prepare_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                if during_progress_status.is_none() {
                    during_progress_status = catalog
                        .inspect_prepare_activity_status("ToyGenome", None)
                        .expect("inspect prepare activity during progress");
                    assert_eq!(progress.phase, "download_sequence");
                }
                false
            })
            .unwrap_err();
        assert!(is_prepare_cancelled_error(&err));

        let during = during_progress_status.expect("captured running prepare activity");
        assert_eq!(during.lifecycle_status, "running");
        assert_eq!(during.phase.as_deref(), Some("download_sequence"));

        let after = catalog
            .inspect_prepare_activity_status("ToyGenome", None)
            .expect("inspect prepare activity after cancel")
            .expect("persisted cancelled prepare activity");
        assert_eq!(after.lifecycle_status, "cancelled");
        assert!(after.finished_at_unix_ms.is_some());
        assert!(
            !prepare_activity_lock_path(&cache_dir.join("toygenome")).exists(),
            "cancelled runs should release the active lock"
        );
        assert!(
            after
                .last_error
                .as_deref()
                .map(is_prepare_cancelled_error)
                .unwrap_or(false)
        );
    }

    #[test]
    fn test_prepare_activity_status_is_removed_after_success() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGT\nACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );

        catalog.prepare_genome_once("ToyGenome").unwrap();
        assert_eq!(
            catalog
                .inspect_prepare_activity_status("ToyGenome", None)
                .expect("inspect prepare activity after success"),
            None
        );
        assert!(
            !prepare_activity_lock_path(&cache_dir.join("toygenome")).exists(),
            "successful runs should remove transient prepare locks"
        );
    }

    #[test]
    fn test_prepare_duplicate_run_reuses_existing_running_activity() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGT\nACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );

        let (entered_tx, entered_rx) = mpsc::channel();
        let (release_tx, release_rx) = mpsc::channel();
        let background_catalog = catalog.clone();
        let background = thread::spawn(move || {
            let mut first_progress = true;
            background_catalog
                .prepare_genome_once_with_progress("ToyGenome", None, &mut |progress| {
                    if first_progress {
                        first_progress = false;
                        entered_tx.send(progress.phase.clone()).unwrap();
                        release_rx.recv().unwrap();
                    }
                    true
                })
                .expect("background prepare should finish")
        });

        let first_phase = entered_rx
            .recv_timeout(std::time::Duration::from_secs(2))
            .expect("background prepare should start");
        assert!(
            !first_phase.is_empty(),
            "background prepare should report a visible phase"
        );

        let reused = catalog
            .prepare_genome_once("ToyGenome")
            .expect("second prepare should reuse the active run");
        assert_eq!(reused.lifecycle_status, "running");
        assert!(reused.reused_existing_activity);
        assert!(
            reused
                .current_activity
                .as_ref()
                .map(|activity| activity.lifecycle_status.as_str())
                == Some("running")
        );

        release_tx.send(()).unwrap();
        let completed = background.join().expect("join background prepare");
        assert_eq!(completed.lifecycle_status, "ready");
        assert!(!completed.reused_existing_activity);
    }

    #[test]
    fn test_stale_prepare_activity_can_be_superseded_by_new_prepare() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGT\nACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let install_dir = cache_dir.join("toygenome");
        fs::create_dir_all(&install_dir).unwrap();
        let status_path = prepare_activity_status_path(&install_dir);
        let lock_path = prepare_activity_lock_path(&install_dir);
        let stale_updated_at = now_unix_ms().saturating_sub(PREPARE_ACTIVITY_STALE_AFTER_MS + 1);
        let stale_status = PrepareGenomeActivityStatus {
            genome_id: "ToyGenome".to_string(),
            status_path: canonical_or_display(&status_path),
            lock_path: Some(canonical_or_display(&lock_path)),
            lifecycle_status: "running".to_string(),
            prepare_mode: PrepareGenomeMode::PrepareOrReuse.label().to_string(),
            phase: Some("download_sequence".to_string()),
            item: Some("stale".to_string()),
            bytes_done: 1,
            bytes_total: Some(10),
            percent: Some(10.0),
            step_id: None,
            step_label: None,
            started_at_unix_ms: stale_updated_at.saturating_sub(10),
            updated_at_unix_ms: stale_updated_at,
            finished_at_unix_ms: None,
            last_error: None,
            owner_pid: Some(424242),
        };
        write_prepare_activity_status(&status_path, &stale_status).unwrap();
        assert!(create_prepare_activity_lock(&lock_path, &stale_status).unwrap());

        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();

        let inspected = catalog
            .inspect_prepare_activity_status("ToyGenome", None)
            .unwrap()
            .expect("stale activity should still be inspectable");
        assert_eq!(inspected.lifecycle_status, "stale");
        assert!(
            inspected
                .last_error
                .as_deref()
                .is_some_and(|value| value.contains("stale"))
        );
        assert!(
            !lock_path.exists(),
            "stale inspection should release abandoned locks"
        );

        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        let report = catalog.prepare_genome_once("ToyGenome").unwrap();
        assert_eq!(report.lifecycle_status, "ready");
        assert!(!report.reused_existing_activity);
    }

    #[cfg(unix)]
    #[test]
    fn test_running_prepare_activity_with_dead_owner_pid_is_marked_stale() {
        let dead_pid = u32::MAX;
        if prepare_activity_owner_pid_is_running(dead_pid) != Some(false) {
            return;
        }
        let td = tempdir().unwrap();
        let root = td.path();

        let cache_dir = root.join("cache");
        let install_dir = cache_dir.join("toygenome");
        fs::create_dir_all(&install_dir).unwrap();
        let status_path = prepare_activity_status_path(&install_dir);
        let lock_path = prepare_activity_lock_path(&install_dir);
        let now = now_unix_ms();
        let running_status = PrepareGenomeActivityStatus {
            genome_id: "ToyGenome".to_string(),
            status_path: canonical_or_display(&status_path),
            lock_path: Some(canonical_or_display(&lock_path)),
            lifecycle_status: "running".to_string(),
            prepare_mode: PrepareGenomeMode::PrepareOrReuse.label().to_string(),
            phase: Some("index_fasta".to_string()),
            item: Some("sequence.fa.fai".to_string()),
            bytes_done: 1,
            bytes_total: Some(10),
            percent: Some(10.0),
            step_id: Some(PrepareGenomeStepId::FastaIndex),
            step_label: Some(PrepareGenomeStepId::FastaIndex.label().to_string()),
            started_at_unix_ms: now.saturating_sub(1_000),
            updated_at_unix_ms: now,
            finished_at_unix_ms: None,
            last_error: None,
            owner_pid: Some(dead_pid),
        };
        write_prepare_activity_status(&status_path, &running_status).unwrap();
        assert!(create_prepare_activity_lock(&lock_path, &running_status).unwrap());

        let catalog_path = root.join("catalog.json");
        fs::write(
            &catalog_path,
            format!(
                r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_local": "toy.fa",
    "annotations_local": "toy.gtf",
    "cache_dir": {}
  }}
}}"#,
                serde_json::json!(cache_dir)
            ),
        )
        .unwrap();
        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();

        let inspected = catalog
            .inspect_prepare_activity_status("ToyGenome", None)
            .unwrap()
            .expect("dead-owner activity should still be inspectable as stale");
        assert_eq!(inspected.lifecycle_status, "stale");
        assert!(
            inspected
                .last_error
                .as_deref()
                .is_some_and(|value| value.contains("owner_pid"))
        );
        assert_eq!(inspected.owner_pid, Some(dead_pid));
        assert!(
            !lock_path.exists(),
            "dead-owner stale inspection should release abandoned locks"
        );
    }

    #[test]
    fn test_prepare_warns_but_succeeds_when_makeblastdb_missing() {
        let td = tempdir().unwrap();
        let root = td.path();

        let fasta_gz = root.join("toy.fa.gz");
        let ann_gz = root.join("toy.gtf.gz");
        write_gzip(&fasta_gz, ">chr1\nACGT\nACGT\n");
        write_gzip(
            &ann_gz,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        );

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyGenome": {{
    "description": "toy test genome",
    "sequence_remote": {},
    "annotations_remote": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(file_url(&fasta_gz)),
            serde_json::json!(file_url(&ann_gz)),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();

        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        let report = catalog.prepare_genome_once("ToyGenome").unwrap();
        assert!(!report.blast_index_ready);
        assert!(!report.warnings.is_empty());
        assert!(
            report
                .warnings
                .iter()
                .any(|w| w.to_ascii_lowercase().contains("makeblastdb"))
        );

        let inspection = catalog
            .inspect_prepared_genome("ToyGenome", None)
            .unwrap()
            .expect("inspection should exist");
        assert!(!inspection.blast_index_ready);
    }

    #[test]
    fn test_parse_annotation_attributes_handles_quoted_semicolons() {
        let attrs = parse_annotation_attributes(
            r#"gene_id "GENE1"; gene_name "A;B"; Dbxref=GeneID:12345,HGNC:HGNC:5;"#,
        );
        assert_eq!(attrs.get("gene_id").map(String::as_str), Some("GENE1"));
        assert_eq!(attrs.get("gene_name").map(String::as_str), Some("A;B"));
        assert_eq!(
            attrs.get("dbxref").map(String::as_str),
            Some("GeneID:12345,HGNC:HGNC:5")
        );
    }

    #[test]
    fn preparation_index_progress_cancels_at_start_checkpoint_and_completion() {
        // Synthetic input slightly above 8 MiB: exercise a real bounded callback,
        // not only the start/completion callbacks used by the small-file fixture.
        let td = tempdir().unwrap();
        let fasta = td.path().join("bounded.fa");
        let fai = td.path().join("bounded.fa.fai");
        let mut bytes = b">chr1\n".to_vec();
        bytes.extend_from_slice("ACGTACGTACGTACGT\n".repeat(500_000).as_bytes());
        fs::write(&fasta, &bytes).unwrap();
        let annotation = td.path().join("bounded.gff3");
        let mut annotation_bytes = b"##gff-version 3\n".to_vec();
        annotation_bytes.extend_from_slice("# synthetic padding\n".repeat(450_000).as_bytes());
        annotation_bytes.extend_from_slice(b"chr1\tsrc\tgene\t1\t10\t.\t+\t.\tID=gene-42;Name=SYN\nchr1\tsrc\tmRNA\t1\t10\t.\t+\t.\tID=rna-A;Parent=gene-42;Name=NM_SYN.1;gene=SYN\n");
        fs::write(&annotation, &annotation_bytes).unwrap();
        for cancel_call in 1..=3 {
            for kind in ["fasta", "genes", "transcripts"] {
                let mut observed = Vec::new();
                let mut callback = |done, total| {
                    observed.push((done, total));
                    observed.len() < cancel_call
                };
                let result = match kind {
                    "fasta" => build_fasta_index_with_progress(&fasta, &fai, &mut callback),
                    "genes" => parse_tabular_annotation_gene_records_with_progress(
                        &annotation,
                        &mut callback,
                    )
                    .map(|_| ()),
                    _ => parse_tabular_annotation_transcript_records_with_progress(
                        &annotation,
                        &mut callback,
                    )
                    .map(|_| ()),
                };
                assert!(result.unwrap_err().contains("cancelled"), "{kind}");
                assert_eq!(observed.len(), cancel_call, "{kind}");
                assert_eq!(observed[0].0, 0);
                if cancel_call >= 2 {
                    assert!(observed[1].0 >= 8 * 1024 * 1024);
                    assert!(observed[1].0 < observed[1].1.unwrap());
                }
                if cancel_call == 3 {
                    assert_eq!(Some(observed[2].0), observed[2].1);
                }
            }
        }
    }

    #[test]
    fn preparation_index_progress_is_bounded_for_many_short_lines() {
        let td = tempdir().unwrap();
        let fasta = td.path().join("many-lines.fa");
        let fai = td.path().join("many-lines.fa.fai");
        let mut fasta_bytes = b">chr1\n".to_vec();
        for _ in 0..10_000 {
            fasta_bytes.extend_from_slice(
                b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
            );
        }
        fs::write(&fasta, fasta_bytes).unwrap();
        let mut fasta_callbacks = 0;
        build_fasta_index_with_progress(&fasta, &fai, |_done, _total| {
            fasta_callbacks += 1;
            true
        })
        .unwrap();
        assert_eq!(fasta_callbacks, 2, "start and completion only below 8 MiB");

        let annotation = td.path().join("many-lines.gff");
        let mut annotation_bytes = b"##gff-version 3\n".to_vec();
        for i in 0..1_000 {
            annotation_bytes.extend_from_slice(
                format!(
                    "chr1\tsrc\tgene\t{}\t{}\t.\t+\t.\tID=gene:G{i};Name=G{i}\n",
                    i * 100 + 1,
                    i * 100 + 90
                )
                .as_bytes(),
            );
            annotation_bytes.extend_from_slice(
                format!(
                    "chr1\tsrc\tmRNA\t{}\t{}\t.\t+\t.\tID=transcript:T{i};gene_id=G{i};gene_name=G{i};transcript_id=T{i}\n",
                    i * 100 + 1,
                    i * 100 + 90
                )
                .as_bytes(),
            );
        }
        fs::write(&annotation, annotation_bytes).unwrap();
        let mut gene_callbacks = 0;
        let (genes, _) =
            parse_tabular_annotation_gene_records_with_progress(&annotation, |_done, _total| {
                gene_callbacks += 1;
                true
            })
            .unwrap();
        assert_eq!(genes.len(), 1_000);
        assert_eq!(gene_callbacks, 2, "start and completion only below 8 MiB");

        let mut transcript_callbacks = 0;
        let transcripts = parse_tabular_annotation_transcript_records_with_progress(
            &annotation,
            |_done, _total| {
                transcript_callbacks += 1;
                true
            },
        )
        .unwrap();
        assert_eq!(transcripts.len(), 1_000);
        assert_eq!(
            transcript_callbacks, 2,
            "start and completion only below 8 MiB"
        );
    }

    #[test]
    fn test_parse_annotation_gene_records_tolerates_unexpected_lines() {
        let td = tempdir().unwrap();
        let path = td.path().join("mixed.gff");
        let mut bytes = vec![];
        bytes.extend_from_slice(b"##gff-version 3\n");
        bytes.extend_from_slice(
            b"chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=gene:GENE1;Name=Gene One;biotype=protein_coding\n",
        );
        bytes.extend_from_slice(
            b"chr1\tsrc\tprotein_coding_gene\t200\t300\t.\t-\t.\tgene_id \"GENE2\"; gene_name \"A;B\"; gene_biotype \"lncRNA\";\n",
        );
        bytes.extend_from_slice(b"chr1\tsrc\tgene\tbad\t400\t.\t+\t.\tID=gene:BAD\n");
        bytes.extend_from_slice(b"chr1\tsrc\tgene\t500\t400\t.\t+\t.\tID=gene:INV\n");
        bytes.extend_from_slice(
            b"chr1\tsrc\tpseudogene\t800\t900\t.\t+\t.\tDbxref=GeneID:12345,HGNC:HGNC:5\n",
        );
        bytes.extend_from_slice(b"chr1\tsrc\tgene\t<1001\t>1050\t.\t+\t.\tID=gene:GENE4\n");
        bytes.extend_from_slice(b"chr1\tsrc\tgene\t1200\t1300\t.\t+\t.\t.\n");
        bytes.extend_from_slice(&[0xff, 0xfe, 0x00, b'\n']);
        fs::write(&path, bytes).unwrap();

        let (genes, report) =
            parse_annotation_gene_records_with_progress(&path, |_done, _total| true).unwrap();
        assert_eq!(genes.len(), 5);
        assert_eq!(report.parsed_gene_records, 5);
        assert_eq!(report.malformed_lines, 3);
        assert!(!report.issue_examples.is_empty());
        assert!(genes.iter().any(|g| g.gene_id.as_deref() == Some("GENE1")
            && g.gene_name.as_deref() == Some("Gene One")
            && g.biotype.as_deref() == Some("protein_coding")));
        assert!(genes.iter().any(|g| g.gene_id.as_deref() == Some("GENE2")
            && g.gene_name.as_deref() == Some("A;B")
            && g.biotype.as_deref() == Some("lncRNA")
            && g.strand == Some('-')));
        assert!(
            genes
                .iter()
                .any(|g| g.gene_id.as_deref() == Some("12345") && g.gene_name.is_none())
        );
        assert!(genes.iter().any(|g| g.gene_id.as_deref() == Some("GENE4")
            && g.start_1based == 1001
            && g.end_1based == 1050));
        assert!(
            genes
                .iter()
                .any(|g| g.gene_id.as_deref() == Some("chr1_1200_1300"))
        );
    }

    #[test]
    fn test_parse_annotation_gene_records_handles_malformed_gtf_fields() {
        let td = tempdir().unwrap();
        let path = td.path().join("malformed.gtf");
        let mut bytes = vec![];
        bytes.extend_from_slice(b"chr1\tsrc\tgene\t1\t10\t.\t+\t.\tgene_id \"G1\"; gene_name \"Good One\"; gene_biotype \"protein_coding\";\n");
        bytes.extend_from_slice(b"chr1 src gene 11 20 . + . gene_id \"BROKEN_SPACES\"\n");
        bytes.extend_from_slice(b"chr1\tsrc\tgene\t21\tthirty\t.\t+\t.\tgene_id \"BROKEN_END\";\n");
        bytes.extend_from_slice(
            b"chr1\tsrc\tgene\t184467440737095516151\t190\t.\t+\t.\tgene_id \"TOO_BIG\";\n",
        );
        bytes.extend_from_slice(b"chr1\tsrc\tgene\t31\t40\t.\t?\t.\tgene_name \"No strand\";\n");
        bytes.extend_from_slice(
            b"chr1\tsrc\tgene\t41\t50\t.\t-\t.\tID=gene:G2;Name=Good Two;gene_biotype=lncRNA\n",
        );
        bytes.extend_from_slice(b"chr1\tsrc\texon\t41\t50\t.\t-\t.\tID=exon:E1\n");
        fs::write(&path, bytes).unwrap();

        let (genes, report) =
            parse_annotation_gene_records_with_progress(&path, |_done, _total| true).unwrap();
        assert_eq!(genes.len(), 3);
        assert_eq!(report.malformed_lines, 3);
        assert!(!report.issue_examples.is_empty());
        assert!(genes.iter().any(|g| {
            g.gene_id.as_deref() == Some("G1")
                && g.gene_name.as_deref() == Some("Good One")
                && g.biotype.as_deref() == Some("protein_coding")
                && g.strand == Some('+')
        }));
        assert!(genes.iter().any(|g| {
            g.gene_id.as_deref() == Some("G2")
                && g.gene_name.as_deref() == Some("Good Two")
                && g.biotype.as_deref() == Some("lncRNA")
                && g.strand == Some('-')
        }));
        assert!(genes.iter().any(|g| {
            g.gene_name.as_deref() == Some("No strand")
                && g.strand.is_none()
                && g.start_1based == 31
                && g.end_1based == 40
        }));
    }

    #[test]
    fn test_build_ncbi_assembly_ftp_urls() {
        let entry = GenomeCatalogEntry {
            ncbi_assembly_accession: Some("gcf_000005845.2".to_string()),
            ncbi_assembly_name: Some("ASM584v2".to_string()),
            ..Default::default()
        };
        let seq = resolve_ncbi_assembly_source("sequence", &entry)
            .unwrap()
            .expect("sequence URL");
        let ann = resolve_ncbi_assembly_source("annotation", &entry)
            .unwrap()
            .expect("annotation URL");
        assert_eq!(
            seq,
            "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz"
        );
        assert_eq!(
            ann,
            "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.gff.gz"
        );
    }

    #[test]
    fn test_ncbi_assembly_source_requires_accession_and_name() {
        let accession_only = GenomeCatalogEntry {
            ncbi_assembly_accession: Some("GCF_000005845.2".to_string()),
            ..Default::default()
        };
        let err = resolve_ncbi_assembly_source("sequence", &accession_only).unwrap_err();
        assert!(err.contains("requires both"));
    }

    #[test]
    fn test_build_genbank_efetch_urls() {
        let _lock = genbank_env_lock().lock().unwrap_or_else(|e| e.into_inner());
        let _env = EnvVarGuard::set(NCBI_EFETCH_ENV_VAR, DEFAULT_NCBI_EFETCH_ENDPOINT);
        let entry = GenomeCatalogEntry {
            genbank_accession: Some("L09137".to_string()),
            ..Default::default()
        };
        let seq = resolve_genbank_accession_source("sequence", &entry)
            .unwrap()
            .expect("sequence URL");
        let ann = resolve_genbank_accession_source("annotation", &entry)
            .unwrap()
            .expect("annotation URL");
        assert_eq!(
            seq,
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=L09137&rettype=fasta&retmode=text"
        );
        assert_eq!(
            ann,
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=L09137&rettype=gbwithparts&retmode=text"
        );
    }

    #[test]
    fn test_source_plan_keeps_genbank_source_type_with_file_override() {
        let _lock = genbank_env_lock().lock().unwrap_or_else(|e| e.into_inner());
        let td = tempdir().unwrap();
        let root = td.path();
        let mock_dir = root.join("mock");
        fs::create_dir_all(&mock_dir).unwrap();
        let efetch_template = format!("file://{}/{{accession}}.{{rettype}}", mock_dir.display());
        let _env = EnvVarGuard::set(NCBI_EFETCH_ENV_VAR, &efetch_template);

        let catalog_path = root.join("catalog.json");
        let catalog = r#"{
  "Helper": {
    "genbank_accession": "L09137"
  }
}"#;
        fs::write(&catalog_path, catalog).unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let plan = catalog.source_plan("Helper", None).unwrap();
        assert_eq!(plan.sequence_source_type, "genbank_accession");
        assert_eq!(plan.annotation_source_type, "genbank_accession");
        assert!(plan.sequence_source.contains("L09137.fasta"));
        assert!(plan.annotation_source.contains("L09137.gbwithparts"));
    }

    #[test]
    fn test_genbank_accession_rejects_unpublished_placeholders() {
        let entry = GenomeCatalogEntry {
            genbank_accession: Some("LOCAL_UNPUBLISHED".to_string()),
            ..Default::default()
        };
        let err = resolve_genbank_accession_source("sequence", &entry).unwrap_err();
        assert!(err.contains("unpublished"));
    }

    #[test]
    fn test_catalog_validation_rejects_inconsistent_helper_fields() {
        let td = tempdir().unwrap();
        let catalog_path = td.path().join("bad_helper_catalog.json");
        let catalog = r#"{
  "BadHelper1": {
    "genbank_accession": "LOCAL_UNPUBLISHED",
    "sequence_local": "local.fa.gz"
  },
  "BadHelper2": {
    "genbank_accession": "L09137",
    "ncbi_assembly_accession": "GCF_000005845.2",
    "ncbi_assembly_name": "ASM584v2"
  }
}"#;
        fs::write(&catalog_path, catalog).unwrap();
        let err = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect_err("catalog validation should fail");
        assert!(err.contains("BadHelper1"));
        assert!(err.contains("local_variant_unpublished"));
        assert!(err.contains("BadHelper2"));
        assert!(err.contains("cannot declare both"));
    }

    #[test]
    fn test_catalog_validation_accepts_unpublished_local_variant() {
        let td = tempdir().unwrap();
        let root = td.path();
        let seq = root.join("vector.fa");
        let ann = root.join("vector.gb");
        fs::write(&seq, ">v\nACGT\n").unwrap();
        fs::write(
            &ann,
            "LOCUS       VEC\nFEATURES             Location/Qualifiers\n",
        )
        .unwrap();
        let catalog_path = root.join("helper_catalog.json");
        let catalog = format!(
            r#"{{
  "Local Helper": {{
    "genbank_accession": "LOCAL_UNPUBLISHED",
    "local_variant_unpublished": true,
    "sequence_local": {},
    "annotations_local": {}
  }}
}}"#,
            serde_json::json!(seq),
            serde_json::json!(ann)
        );
        fs::write(&catalog_path, catalog).unwrap();
        GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect("catalog validation should accept unpublished local variant");
    }

    #[test]
    fn test_catalog_validation_rejects_unpublished_flag_without_placeholder() {
        let td = tempdir().unwrap();
        let catalog_path = td.path().join("bad_helper_catalog.json");
        let catalog = r#"{
  "BadHelper": {
    "genbank_accession": "L09137",
    "local_variant_unpublished": true
  }
}"#;
        fs::write(&catalog_path, catalog).unwrap();
        let err = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect_err("catalog validation should fail");
        assert!(err.contains("local_variant_unpublished"));
        assert!(err.contains("placeholder"));
    }

    #[test]
    fn test_local_missing_falls_back_to_genbank_accession_source() {
        let _lock = genbank_env_lock().lock().unwrap_or_else(|e| e.into_inner());
        let _env = EnvVarGuard::set(NCBI_EFETCH_ENV_VAR, DEFAULT_NCBI_EFETCH_ENDPOINT);
        let entry = GenomeCatalogEntry {
            sequence_local: Some("missing/local.fa.gz".to_string()),
            genbank_accession: Some("L09137".to_string()),
            ..Default::default()
        };
        let mut entries = HashMap::new();
        entries.insert("Vec".to_string(), entry.clone());
        let catalog = GenomeCatalog {
            entries,
            catalog_base_dir: PathBuf::from("."),
            catalog_path: None,
            catalog_origin_label: "<inline test catalog>".to_string(),
            helper_semantics_vocabulary: HelperConstructVocabularyIndex::default(),
        };
        let source = catalog
            .resolve_source(
                "Vec",
                "sequence",
                entry.sequence_local.as_ref(),
                entry.sequence_remote.as_ref(),
                &entry,
            )
            .unwrap();
        assert!(source.contains("db=nuccore&id=L09137"));
        assert!(source.contains("rettype=fasta"));
    }

    #[test]
    fn test_entry_resolves_ncbi_assembly_alias_and_accession() {
        let mut entries = HashMap::new();
        entries.insert(
            "Human GRCh38 NCBI RefSeq GCF_000001405.40".to_string(),
            GenomeCatalogEntry {
                ncbi_assembly_accession: Some("GCF_000001405.40".to_string()),
                ncbi_assembly_name: Some("GRCh38.p14".to_string()),
                sequence_remote: Some("https://example.invalid/grch38.fa.gz".to_string()),
                annotations_remote: Some("https://example.invalid/grch38.gtf.gz".to_string()),
                ..Default::default()
            },
        );
        let catalog = GenomeCatalog {
            entries,
            catalog_base_dir: PathBuf::from("."),
            catalog_path: None,
            catalog_origin_label: "<inline test catalog>".to_string(),
            helper_semantics_vocabulary: HelperConstructVocabularyIndex::default(),
        };

        assert!(catalog.source_plan("GRCh38.p14", None).is_ok());
        assert!(catalog.source_plan("gcf_000001405.40", None).is_ok());
    }

    #[test]
    fn test_entry_alias_rejects_ambiguous_matches() {
        let mut entries = HashMap::new();
        entries.insert(
            "GenomeA".to_string(),
            GenomeCatalogEntry {
                ncbi_assembly_name: Some("GRCh38.p14".to_string()),
                sequence_remote: Some("https://example.invalid/a.fa.gz".to_string()),
                annotations_remote: Some("https://example.invalid/a.gtf.gz".to_string()),
                ..Default::default()
            },
        );
        entries.insert(
            "GenomeB".to_string(),
            GenomeCatalogEntry {
                ncbi_assembly_name: Some("GRCh38.p14".to_string()),
                sequence_remote: Some("https://example.invalid/b.fa.gz".to_string()),
                annotations_remote: Some("https://example.invalid/b.gtf.gz".to_string()),
                ..Default::default()
            },
        );
        let catalog = GenomeCatalog {
            entries,
            catalog_base_dir: PathBuf::from("."),
            catalog_path: None,
            catalog_origin_label: "<inline test catalog>".to_string(),
            helper_semantics_vocabulary: HelperConstructVocabularyIndex::default(),
        };

        let err = catalog.source_plan("GRCh38.p14", None).unwrap_err();
        assert!(err.contains("matches multiple catalog entries"));
    }

    #[test]
    fn test_entry_resolves_custom_aliases() {
        let mut entries = HashMap::new();
        entries.insert(
            "pGEX_like_vector".to_string(),
            GenomeCatalogEntry {
                aliases: vec!["pGEX GST Factor Xa".to_string()],
                sequence_remote: Some("https://example.invalid/pgex.fa.gz".to_string()),
                annotations_remote: Some("https://example.invalid/pgex.gb.gz".to_string()),
                ..Default::default()
            },
        );
        let catalog = GenomeCatalog {
            entries,
            catalog_base_dir: PathBuf::from("."),
            catalog_path: None,
            catalog_origin_label: "<inline test catalog>".to_string(),
            helper_semantics_vocabulary: HelperConstructVocabularyIndex::default(),
        };

        assert!(catalog.source_plan("pGEX GST Factor Xa", None).is_ok());
    }

    #[test]
    fn test_metadata_only_catalog_candidate_without_sequence_source_is_valid() {
        let td = tempdir().unwrap();
        let catalog_path = td.path().join("helper_candidates.json");
        fs::write(
            &catalog_path,
            r#"{
  "Local vector candidate": {
    "description": "Metadata-only vector candidate",
    "sequence_availability": "source sequence not yet bundled",
    "redistribution_status": "review required before sequence redistribution",
    "biological_safety_note": "confirm local classification",
    "usable_as_empty_backbone": true,
    "helper_kind": "plasmid_vector",
    "host_system": "Escherichia coli"
  }
}"#,
        )
        .unwrap();

        let catalog = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect("metadata-only candidate catalog should validate");
        let rows = catalog.list_entries(Some("redistribution"));
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].usable_as_empty_backbone, Some(true));
        assert!(catalog.source_plan("Local vector candidate", None).is_err());
    }

    #[test]
    fn test_helper_vector_doctor_and_cards_project_structured_fields() {
        let mut entries = HashMap::new();
        entries.insert(
            "Display phagemid".to_string(),
            GenomeCatalogEntry {
                summary: Some("Display vector".to_string()),
                aliases: vec!["pDisplay".to_string()],
                helper_kind: Some("plasmid_vector".to_string()),
                host_system: Some("Escherichia coli".to_string()),
                sequence_availability: Some("metadata-only candidate".to_string()),
                redistribution_status: Some("review required".to_string()),
                biological_safety_note: Some("confirm local classification".to_string()),
                usable_as_empty_backbone: Some(true),
                semantics: Some(HelperConstructSemantics {
                    schema: Some("gentle.helper_semantics.v1".to_string()),
                    affordances: vec!["phagemid_display".to_string()],
                    constraints: vec!["metadata_only_until_sequence_terms_reviewed".to_string()],
                    components: vec![HelperConstructComponent {
                        id: "f1_origin".to_string(),
                        kind: "origin".to_string(),
                        label: Some("f1 origin".to_string()),
                        description: None,
                        tags: vec!["phagemid".to_string()],
                        attributes: HashMap::new(),
                    }],
                    relationships: vec![],
                }),
                ..Default::default()
            },
        );
        entries.insert(
            "Bad helper phage".to_string(),
            GenomeCatalogEntry {
                helper_kind: Some("helper_phage".to_string()),
                host_system: Some("Escherichia coli".to_string()),
                sequence_availability: Some("metadata-only candidate".to_string()),
                redistribution_status: Some("review required".to_string()),
                biological_safety_note: Some("confirm local classification".to_string()),
                usable_as_empty_backbone: Some(true),
                ..Default::default()
            },
        );
        entries.insert(
            "Host Synthetic coli".to_string(),
            GenomeCatalogEntry {
                ncbi_taxonomy_id: Some(562),
                sequence_remote: Some("https://example.invalid/host.fa.gz".to_string()),
                annotations_remote: Some("https://example.invalid/host.gff.gz".to_string()),
                ..Default::default()
            },
        );
        let catalog = GenomeCatalog {
            entries,
            catalog_base_dir: PathBuf::from("."),
            catalog_path: None,
            catalog_origin_label: "<inline test catalog>".to_string(),
            helper_semantics_vocabulary: HelperConstructVocabularyIndex::default(),
        };

        let doctor = catalog.doctor_helper_vector_catalog("test catalog");
        assert!(doctor.issues.iter().any(|issue| {
            issue.helper_id == "Bad helper phage"
                && issue.code == "helper-phage-marked-empty-backbone"
                && issue.severity == "error"
        }));
        assert!(
            !doctor
                .issues
                .iter()
                .any(|issue| issue.helper_id == "Host Synthetic coli")
        );

        let cards = catalog.helper_vector_cards("test catalog", Some("pDisplay"));
        assert_eq!(cards.card_count, 1);
        let card = &cards.cards[0];
        assert_eq!(card.helper_id, "Display phagemid");
        assert!(card.metadata_only_candidate);
        assert_eq!(card.affordances, vec!["phagemid_display".to_string()]);
        assert_eq!(card.components[0].kind, "origin");
    }

    #[test]
    fn test_list_entries_filter_matches_semantic_helper_metadata() {
        let mut entries = HashMap::new();
        entries.insert(
            "pGEX_like_vector".to_string(),
            GenomeCatalogEntry {
                summary: Some(
                    "E. coli GST fusion vector with Factor Xa cleavage and in-frame MCS"
                        .to_string(),
                ),
                aliases: vec!["pGEX".to_string(), "GST fusion vector".to_string()],
                tags: vec!["expression".to_string(), "purification".to_string()],
                search_terms: vec!["factor xa".to_string(), "mcs".to_string()],
                species: Some("synthetic construct".to_string()),
                helper_kind: Some("plasmid_vector".to_string()),
                host_system: Some("Escherichia coli".to_string()),
                sequence_availability: Some("metadata-only candidate".to_string()),
                redistribution_status: Some("review required".to_string()),
                biological_safety_note: Some("confirm local classification".to_string()),
                usable_as_empty_backbone: Some(true),
                procurement: Some(CatalogProcurementInfo {
                    vendor_name: Some("lab_local".to_string()),
                    catalog_number: Some("PGEX-001".to_string()),
                    order_url: Some("https://example.invalid/order/pgex".to_string()),
                    reference_url: None,
                    notes: Some("Curated in-house backbone".to_string()),
                }),
                semantics: Some(HelperConstructSemantics {
                    schema: Some("gentle.helper_semantics.v1".to_string()),
                    affordances: vec![
                        "bacterial_expression".to_string(),
                        "affinity_purification".to_string(),
                        "protease_tag_removal".to_string(),
                    ],
                    constraints: vec!["reading_frame_must_be_preserved".to_string()],
                    components: vec![
                        HelperConstructComponent {
                            id: "gst_tag".to_string(),
                            kind: "fusion_tag".to_string(),
                            label: Some("GST".to_string()),
                            description: Some("Glutathione affinity tag".to_string()),
                            tags: vec!["purification".to_string()],
                            attributes: HashMap::from([(
                                "position".to_string(),
                                "n_terminal".to_string(),
                            )]),
                        },
                        HelperConstructComponent {
                            id: "factor_xa_site".to_string(),
                            kind: "protease_site".to_string(),
                            label: Some("Factor Xa".to_string()),
                            description: Some("Protease cleavage site".to_string()),
                            tags: vec!["cleavage".to_string()],
                            attributes: HashMap::new(),
                        },
                    ],
                    relationships: vec![HelperConstructRelationship {
                        subject: "gst_tag".to_string(),
                        predicate: "upstream_of".to_string(),
                        object: "factor_xa_site".to_string(),
                        note: Some("Tag removal before MCS".to_string()),
                    }],
                }),
                sequence_remote: Some("https://example.invalid/pgex.fa.gz".to_string()),
                annotations_remote: Some("https://example.invalid/pgex.gb.gz".to_string()),
                ..Default::default()
            },
        );
        let catalog = GenomeCatalog {
            entries,
            catalog_base_dir: PathBuf::from("."),
            catalog_path: None,
            catalog_origin_label: "<inline test catalog>".to_string(),
            helper_semantics_vocabulary: HelperConstructVocabularyIndex::default(),
        };

        assert_eq!(catalog.list_entries(Some("pGEX")).len(), 1);
        let factor_rows = catalog.list_entries(Some("factor xa"));
        assert_eq!(factor_rows.len(), 1);
        assert_eq!(catalog.list_entries(Some("affinity purification")).len(), 1);
        assert_eq!(catalog.list_entries(Some("Escherichia coli")).len(), 1);
        assert_eq!(catalog.list_entries(Some("metadata-only")).len(), 1);
        assert_eq!(
            catalog
                .list_entries(Some("usable_as_empty_backbone=true"))
                .len(),
            1
        );
        assert_eq!(catalog.list_entries(Some("PGEX-001")).len(), 1);
        assert!(catalog.list_entries(Some("yeast secretion")).is_empty());

        assert_eq!(
            factor_rows[0].sequence_availability.as_deref(),
            Some("metadata-only candidate")
        );
        assert_eq!(
            factor_rows[0].redistribution_status.as_deref(),
            Some("review required")
        );
        assert_eq!(
            factor_rows[0].biological_safety_note.as_deref(),
            Some("confirm local classification")
        );
        assert_eq!(factor_rows[0].usable_as_empty_backbone, Some(true));

        let interpretation = factor_rows[0]
            .interpretation
            .as_ref()
            .expect("normalized interpretation");
        assert_eq!(
            interpretation.helper_kinds,
            vec!["plasmid_vector".to_string()]
        );
        assert_eq!(
            interpretation.host_systems,
            vec!["Escherichia coli".to_string()]
        );
        assert_eq!(
            interpretation.offered_functions,
            vec![
                "affinity_purification".to_string(),
                "bacterial_expression".to_string(),
                "fusion_tagging".to_string(),
                "protease_cleavage".to_string(),
                "protease_tag_removal".to_string(),
            ]
        );
        assert_eq!(
            interpretation.procurement_channels,
            vec![
                "order_url_available".to_string(),
                "vendor_catalog".to_string(),
                "vendor_named".to_string(),
            ]
        );
        assert_eq!(interpretation.components.len(), 2);
        assert_eq!(
            interpretation.components[0].attributes.get("position"),
            Some(&"n_terminal".to_string())
        );
        assert!(interpretation.normalized_terms.iter().any(|term| {
            term.axis == "component_kind"
                && term.value == "fusion_tag"
                && term.source == "component:gst_tag"
        }));
        assert!(
            interpretation
                .normalized_terms
                .iter()
                .any(|term| { term.axis == "host_system" && term.value == "escherichia_coli" })
        );
        let routine_hint_families = interpretation
            .routine_hints
            .iter()
            .map(|hint| hint.family.as_str())
            .collect::<BTreeSet<_>>();
        assert!(routine_hint_families.contains("gibson"));
        assert!(routine_hint_families.contains("infusion"));
        assert!(routine_hint_families.contains("nebuilder_hifi"));
    }

    #[test]
    fn test_helper_semantics_vocabulary_project_overlay_enriches_interpretation() {
        let _env_lock = cache_dir_env_lock().lock().unwrap();
        let td = tempdir().unwrap();
        let project_root = td.path().join("project");
        let vocabulary_dir = project_root
            .join(".gentle")
            .join("catalogs")
            .join("helper_semantics_vocabulary.d");
        fs::create_dir_all(&vocabulary_dir).unwrap();
        fs::write(
            vocabulary_dir.join("solubility.json"),
            r#"{
  "schema": "gentle.helper_semantics_vocabulary.v1",
  "terms": [
    {
      "axis": "component_kind",
      "value": "solubility_tag",
      "label": "Solubility tag",
      "description": "Project-local coding tag used to improve soluble expression.",
      "aliases": ["mbp_tag"],
      "routine_hints": [
        {
          "family": "gibson",
          "rationale": "Project vocabulary marks solubility_tag as frame-sensitive.",
          "source_terms": ["component_kind:solubility_tag"]
        }
      ]
    }
  ]
}"#,
        )
        .unwrap();

        let catalog_path = td.path().join("helper_catalog.json");
        fs::write(
            &catalog_path,
            r#"{
  "Custom MBP vector": {
    "description": "Project-local MBP fusion helper",
    "sequence_remote": "https://example.invalid/mbp.fa.gz",
    "annotations_remote": "https://example.invalid/mbp.gb.gz",
    "helper_kind": "plasmid_vector",
    "semantics": {
      "schema": "gentle.helper_semantics.v1",
      "components": [
        {
          "id": "mbp",
          "kind": "MBP tag",
          "label": "MBP",
          "tags": ["solubility"]
        }
      ]
    }
  }
}"#,
        )
        .unwrap();

        let _asset_root = EnvVarGuard::set(
            BUILTIN_ASSET_ROOT_ENV,
            &td.path().join("empty-assets").to_string_lossy(),
        );
        let _system_root = EnvVarGuard::set(
            SYSTEM_CONFIG_ROOT_ENV,
            &td.path().join("empty-system").to_string_lossy(),
        );
        let _xdg_root = EnvVarGuard::set(
            "XDG_CONFIG_HOME",
            &td.path().join("empty-xdg").to_string_lossy(),
        );
        let _project_root = EnvVarGuard::set(PROJECT_ROOT_ENV, &project_root.to_string_lossy());

        let catalog = GenomeCatalog::from_json_file(&catalog_path.to_string_lossy()).unwrap();
        let interpretation = catalog
            .helper_construct_interpretation("Custom MBP vector")
            .unwrap()
            .expect("helper interpretation");
        let solubility_term = interpretation
            .normalized_terms
            .iter()
            .find(|term| term.axis == "component_kind" && term.value == "solubility_tag")
            .expect("solubility vocabulary term");
        assert_eq!(solubility_term.label.as_deref(), Some("MBP tag"));
        assert_eq!(
            solubility_term.vocabulary_label.as_deref(),
            Some("Solubility tag")
        );
        assert!(
            solubility_term
                .vocabulary_description
                .as_deref()
                .unwrap_or_default()
                .contains("soluble expression")
        );
        assert!(
            solubility_term
                .vocabulary_source
                .as_deref()
                .unwrap_or_default()
                .contains("solubility.json")
        );
        assert!(interpretation.routine_hints.iter().any(|hint| {
            hint.family == "gibson"
                && hint
                    .source_terms
                    .iter()
                    .any(|term| term == "component_kind:solubility_tag")
        }));
    }

    #[test]
    fn test_directory_catalog_loads_multiple_json_fragments() {
        let td = tempdir().unwrap();
        let catalog_dir = td.path().join("catalog.d");
        fs::create_dir_all(&catalog_dir).unwrap();
        fs::write(
            catalog_dir.join("01-human.json"),
            r#"{
  "Human GRCh38 Ensembl 116": {
    "sequence_remote": "https://example.invalid/grch38.fa.gz",
    "annotations_remote": "https://example.invalid/grch38.gtf.gz",
    "species": "Homo sapiens",
    "tags": ["human", "reference"]
  }
}"#,
        )
        .unwrap();
        fs::write(
            catalog_dir.join("02-helper.json"),
            r#"{
  "pGEX_like_vector": {
    "sequence_remote": "https://example.invalid/pgex.fa.gz",
    "annotations_remote": "https://example.invalid/pgex.gb.gz",
    "helper_kind": "plasmid_vector",
    "search_terms": ["gst", "factor xa"]
  }
}"#,
        )
        .unwrap();

        let catalog = GenomeCatalog::from_json_file(&catalog_dir.to_string_lossy()).unwrap();
        assert_eq!(
            catalog.list_genomes(),
            vec![
                "Human GRCh38 Ensembl 116".to_string(),
                "pGEX_like_vector".to_string()
            ]
        );
        assert_eq!(catalog.catalog_path(), None);
        assert_eq!(
            catalog.catalog_origin_label(),
            catalog_dir.to_string_lossy()
        );
        assert_eq!(catalog.list_entries(Some("factor xa")).len(), 1);
        assert_eq!(catalog.list_entries(Some("homo sapiens")).len(), 1);
    }

    #[test]
    fn test_directory_catalog_rejects_duplicate_entry_ids() {
        let td = tempdir().unwrap();
        let catalog_dir = td.path().join("catalog.d");
        fs::create_dir_all(&catalog_dir).unwrap();
        fs::write(
            catalog_dir.join("01-a.json"),
            r#"{
  "DuplicateVector": {
    "sequence_remote": "https://example.invalid/a.fa.gz",
    "annotations_remote": "https://example.invalid/a.gb.gz"
  }
}"#,
        )
        .unwrap();
        fs::write(
            catalog_dir.join("02-b.json"),
            r#"{
  "DuplicateVector": {
    "sequence_remote": "https://example.invalid/b.fa.gz",
    "annotations_remote": "https://example.invalid/b.gb.gz"
  }
}"#,
        )
        .unwrap();

        let err = GenomeCatalog::from_json_file(&catalog_dir.to_string_lossy()).unwrap_err();
        assert!(err.contains("Duplicate genome/helper entry 'DuplicateVector'"));
    }

    #[test]
    fn test_default_reference_catalog_discovery_merges_builtin_system_user_and_project_sources() {
        let _env_lock = cache_dir_env_lock().lock().unwrap();
        let td = tempdir().unwrap();
        let built_in_root = td.path().join("builtin");
        let system_root = td.path().join("system");
        let xdg_root = td.path().join("xdg");
        let project_root = td.path().join("project");

        write_discovery_catalog_entry(
            &built_in_root.join("assets").join("genomes.json"),
            "BuiltInGenome",
        );
        write_discovery_catalog_entry(
            &system_root
                .join("catalogs")
                .join("genomes.d")
                .join("system.json"),
            "SystemGenome",
        );
        write_discovery_catalog_entry(
            &xdg_root
                .join("gentle")
                .join("catalogs")
                .join("genomes.d")
                .join("user.json"),
            "UserGenome",
        );
        write_discovery_catalog_entry(
            &project_root
                .join(".gentle")
                .join("catalogs")
                .join("genomes.d")
                .join("project.json"),
            "ProjectGenome",
        );

        let _asset_root =
            EnvVarGuard::set(BUILTIN_ASSET_ROOT_ENV, &built_in_root.to_string_lossy());
        let _system_root = EnvVarGuard::set(SYSTEM_CONFIG_ROOT_ENV, &system_root.to_string_lossy());
        let _xdg_root = EnvVarGuard::set("XDG_CONFIG_HOME", &xdg_root.to_string_lossy());
        let _project_root = EnvVarGuard::set(PROJECT_ROOT_ENV, &project_root.to_string_lossy());

        let catalog = GenomeCatalog::from_default_discovery(false).expect("load discovery chain");
        assert_eq!(
            catalog.list_genomes(),
            vec![
                "BuiltInGenome".to_string(),
                "ProjectGenome".to_string(),
                "SystemGenome".to_string(),
                "UserGenome".to_string()
            ]
        );
        assert!(catalog.catalog_path().is_none());
        assert!(
            catalog
                .catalog_origin_label()
                .contains("default reference catalog discovery")
        );
    }

    #[test]
    fn test_default_reference_catalog_discovery_rejects_duplicate_ids_across_roots() {
        let _env_lock = cache_dir_env_lock().lock().unwrap();
        let td = tempdir().unwrap();
        let built_in_root = td.path().join("builtin");
        let project_root = td.path().join("project");

        write_discovery_catalog_entry(
            &built_in_root.join("assets").join("genomes.json"),
            "SharedGenome",
        );
        write_discovery_catalog_entry(
            &project_root
                .join(".gentle")
                .join("catalogs")
                .join("genomes.d")
                .join("project.json"),
            "SharedGenome",
        );

        let _asset_root =
            EnvVarGuard::set(BUILTIN_ASSET_ROOT_ENV, &built_in_root.to_string_lossy());
        let _project_root = EnvVarGuard::set(PROJECT_ROOT_ENV, &project_root.to_string_lossy());
        let _system_root = EnvVarGuard::set(
            SYSTEM_CONFIG_ROOT_ENV,
            &td.path().join("empty-system").to_string_lossy(),
        );
        let _xdg_root = EnvVarGuard::set(
            "XDG_CONFIG_HOME",
            &td.path().join("empty-xdg").to_string_lossy(),
        );

        let err =
            GenomeCatalog::from_default_discovery(false).expect_err("duplicate discovery ids");
        assert!(err.contains("Duplicate genome/helper entry 'SharedGenome'"));
    }

    #[test]
    fn test_resolve_prepared_genome_id_falls_back_to_unique_compatible_assembly() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("grch38.fa");
        let ann = root.join("grch38.gtf");
        fs::write(&fasta, ">chr1\nACGTACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();
        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "Human GRCh38 Ensembl 116": {{
    "ncbi_taxonomy_id": 9606,
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }},
  "Human GRCh38 NCBI RefSeq GCF_000001405.40": {{
    "ncbi_taxonomy_id": 9606,
    "ncbi_assembly_accession": "GCF_000001405.40",
    "ncbi_assembly_name": "GRCh38.p14",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir),
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect("load catalog");
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog
            .prepare_genome_once("Human GRCh38 Ensembl 116")
            .expect("prepare compatible assembly");

        let resolved = catalog
            .resolve_prepared_genome_id("GRCh38.p14", None)
            .expect("resolve compatible prepared fallback");
        assert_eq!(resolved.resolved_genome_id, "Human GRCh38 Ensembl 116");
        assert!(
            resolved
                .fallback_warning
                .as_deref()
                .map(|msg| msg.contains("compatible prepared genome"))
                .unwrap_or(false)
        );

        let seq = catalog
            .get_sequence_region("GRCh38.p14", "chr1", 1, 4)
            .expect("extract sequence via fallback");
        assert_eq!(seq, "ACGT");
        assert!(
            catalog
                .get_exact_sequence_region_with_cache("GRCh38.p14", "chr1", 1, 4, None)
                .is_err(),
            "evidence attachment must not reuse a compatible entry when the exact entry is unprepared"
        );
    }

    #[test]
    fn test_resolve_prepared_genome_id_lists_options_for_ambiguous_compatible_entries() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("grch38.fa");
        let ann = root.join("grch38.gtf");
        fs::write(&fasta, ">chr1\nACGTACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();
        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "Human GRCh38 Ensembl 113": {{
    "ncbi_taxonomy_id": 9606,
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }},
  "Human GRCh38 Ensembl 116": {{
    "ncbi_taxonomy_id": 9606,
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }},
  "Human GRCh38 NCBI RefSeq GCF_000001405.40": {{
    "ncbi_taxonomy_id": 9606,
    "ncbi_assembly_accession": "GCF_000001405.40",
    "ncbi_assembly_name": "GRCh38.p14",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir),
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir),
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect("load catalog");
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog
            .prepare_genome_once("Human GRCh38 Ensembl 113")
            .expect("prepare first compatible assembly");
        catalog
            .prepare_genome_once("Human GRCh38 Ensembl 116")
            .expect("prepare second compatible assembly");

        let err = catalog
            .resolve_prepared_genome_id("GRCh38.p14", None)
            .expect_err("ambiguous compatible options should require explicit selection");
        assert!(err.contains("Compatible prepared options"));
        assert!(err.contains("Human GRCh38 Ensembl 113"));
        assert!(err.contains("Human GRCh38 Ensembl 116"));
    }

    #[test]
    fn test_resolve_prepared_genome_id_policy_off_requires_explicit_selection() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("grch38.fa");
        let ann = root.join("grch38.gtf");
        fs::write(&fasta, ">chr1\nACGTACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();
        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "Human GRCh38 Ensembl 116": {{
    "ncbi_taxonomy_id": 9606,
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }},
  "Human GRCh38 NCBI RefSeq GCF_000001405.40": {{
    "ncbi_taxonomy_id": 9606,
    "ncbi_assembly_accession": "GCF_000001405.40",
    "ncbi_assembly_name": "GRCh38.p14",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir),
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect("load catalog");
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog
            .prepare_genome_once("Human GRCh38 Ensembl 116")
            .expect("prepare compatible assembly");

        let err = catalog
            .resolve_prepared_genome_id_with_policy(
                "GRCh38.p14",
                None,
                PreparedGenomeFallbackPolicy::Off,
            )
            .expect_err("policy off should reject compatibility fallback");
        assert!(err.contains("policy is 'off'"));
        assert!(err.contains("Human GRCh38 Ensembl 116"));
    }

    #[test]
    fn test_resolve_prepared_genome_id_policy_always_explicit_requires_selection_even_when_unique()
    {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("grch38.fa");
        let ann = root.join("grch38.gtf");
        fs::write(&fasta, ">chr1\nACGTACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();
        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "Human GRCh38 Ensembl 116": {{
    "ncbi_taxonomy_id": 9606,
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }},
  "Human GRCh38 NCBI RefSeq GCF_000001405.40": {{
    "ncbi_taxonomy_id": 9606,
    "ncbi_assembly_accession": "GCF_000001405.40",
    "ncbi_assembly_name": "GRCh38.p14",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir),
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect("load catalog");
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog
            .prepare_genome_once("Human GRCh38 Ensembl 116")
            .expect("prepare compatible assembly");

        let err = catalog
            .resolve_prepared_genome_id_with_policy(
                "GRCh38.p14",
                None,
                PreparedGenomeFallbackPolicy::AlwaysExplicit,
            )
            .expect_err("always_explicit should require explicit selection");
        assert!(err.contains("requires explicit selection"));
        assert!(err.contains("Human GRCh38 Ensembl 116"));
    }

    #[test]
    fn test_inspect_prepared_genome_compatibility_reports_exact_and_options() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("grch38.fa");
        let ann = root.join("grch38.gtf");
        fs::write(&fasta, ">chr1\nACGTACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"MYGENE\";\n",
        )
        .unwrap();
        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "Human GRCh38 Ensembl 116": {{
    "ncbi_taxonomy_id": 9606,
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }},
  "Human GRCh38 NCBI RefSeq GCF_000001405.40": {{
    "ncbi_taxonomy_id": 9606,
    "ncbi_assembly_accession": "GCF_000001405.40",
    "ncbi_assembly_name": "GRCh38.p14",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir),
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect("load catalog");
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog
            .prepare_genome_once("Human GRCh38 Ensembl 116")
            .expect("prepare compatible assembly");

        let inspection = catalog
            .inspect_prepared_genome_compatibility("GRCh38.p14", None)
            .expect("inspect compatibility");
        assert!(!inspection.exact_prepared);
        assert_eq!(
            inspection.requested_catalog_key,
            "Human GRCh38 NCBI RefSeq GCF_000001405.40"
        );
        assert_eq!(
            inspection.compatible_prepared_options,
            vec!["Human GRCh38 Ensembl 116".to_string()]
        );
    }

    #[test]
    fn test_effective_cache_dir_uses_reference_env_override_for_default_reference_cache() {
        let _lock = cache_dir_env_lock().lock().expect("cache dir env lock");
        let td = tempdir().unwrap();
        let catalog_path = td.path().join("catalog.json");
        fs::write(
            &catalog_path,
            r#"{
  "ToyGenome": {
    "sequence_local": "toy.fa",
    "annotations_local": "toy.gtf",
    "cache_dir": "data/genomes"
  }
}"#,
        )
        .unwrap();
        let shared_cache = td.path().join("shared_reference_cache");
        let _guard = EnvVarGuard::set(
            REFERENCE_GENOME_CACHE_DIR_ENV,
            shared_cache.to_string_lossy().as_ref(),
        );
        let catalog = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect("load catalog");
        assert_eq!(
            catalog.effective_cache_dir("ToyGenome", None).unwrap(),
            shared_cache.display().to_string()
        );
    }

    #[test]
    fn test_effective_cache_dir_uses_helper_env_override_for_default_helper_cache() {
        let _lock = cache_dir_env_lock().lock().expect("cache dir env lock");
        let td = tempdir().unwrap();
        let catalog_path = td.path().join("catalog.json");
        fs::write(
            &catalog_path,
            r#"{
  "HelperGenome": {
    "sequence_local": "toy.fa",
    "annotations_local": "toy.gtf",
    "cache_dir": "data/helper_genomes"
  }
}"#,
        )
        .unwrap();
        let shared_cache = td.path().join("shared_helper_cache");
        let _guard = EnvVarGuard::set(
            HELPER_GENOME_CACHE_DIR_ENV,
            shared_cache.to_string_lossy().as_ref(),
        );
        let catalog = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect("load catalog");
        assert_eq!(
            catalog.effective_cache_dir("HelperGenome", None).unwrap(),
            shared_cache.display().to_string()
        );
    }

    #[test]
    fn test_parse_genbank_annotation_records_pgex() {
        let (genes, report) = parse_annotation_gene_records_with_progress(
            Path::new("test_files/pGEX-3X.gb"),
            |_done, _total| true,
        )
        .unwrap();
        assert!(!genes.is_empty());
        assert_eq!(report.source_format, "genbank");
        assert!(
            genes
                .iter()
                .any(|g| g.biotype.as_deref() == Some("promoter"))
        );
        assert!(genes.iter().any(|g| {
            g.biotype.as_deref() == Some("origin_of_replication")
                && g.start_1based <= 2978
                && g.end_1based >= 2978
        }));
        assert!(genes.iter().any(|g| {
            let is_bla = g
                .gene_name
                .as_ref()
                .map(|name| name.eq_ignore_ascii_case("bla"))
                .unwrap_or(false)
                || g.gene_id
                    .as_ref()
                    .map(|id| id.eq_ignore_ascii_case("bla"))
                    .unwrap_or(false);
            is_bla
                && (1289..=1291).contains(&g.start_1based)
                && (2219..=2221).contains(&g.end_1based)
        }));
    }

    #[test]
    fn test_parse_xml_annotation_records_toy_small() {
        let (xml_genes, report) = parse_annotation_gene_records_with_progress(
            Path::new("test_files/fixtures/import_parity/toy.small.gbseq.xml"),
            |_done, _total| true,
        )
        .expect("parse XML GBSeq annotations");
        let (genbank_genes, _) = parse_annotation_gene_records_with_progress(
            Path::new("test_files/fixtures/import_parity/toy.small.gb"),
            |_done, _total| true,
        )
        .expect("parse GenBank toy annotations");
        assert_eq!(report.source_format, "xml_gbseq");
        for gene_name in ["toyA", "toyB"] {
            let from_xml = xml_genes
                .iter()
                .find(|g| g.gene_name.as_deref() == Some(gene_name))
                .expect("gene should exist in XML parse");
            let from_genbank = genbank_genes
                .iter()
                .find(|g| g.gene_name.as_deref() == Some(gene_name))
                .expect("gene should exist in GenBank parse");
            assert_eq!(from_xml.start_1based, from_genbank.start_1based);
            assert_eq!(from_xml.end_1based, from_genbank.end_1based);
            assert_eq!(from_xml.strand, from_genbank.strand);
        }
    }

    #[test]
    fn test_parse_xml_annotation_records_toy_small_insdset() {
        let (insd_genes, report) = parse_annotation_gene_records_with_progress(
            Path::new("test_files/fixtures/import_parity/toy.small.insdseq.xml"),
            |_done, _total| true,
        )
        .expect("parse XML INSDSeq annotations");
        let (genbank_genes, _) = parse_annotation_gene_records_with_progress(
            Path::new("test_files/fixtures/import_parity/toy.small.gb"),
            |_done, _total| true,
        )
        .expect("parse GenBank toy annotations");
        assert_eq!(report.source_format, "xml_insdseq");
        for gene_name in ["toyA", "toyB"] {
            let from_insd = insd_genes
                .iter()
                .find(|g| g.gene_name.as_deref() == Some(gene_name))
                .expect("gene should exist in INSD XML parse");
            let from_genbank = genbank_genes
                .iter()
                .find(|g| g.gene_name.as_deref() == Some(gene_name))
                .expect("gene should exist in GenBank parse");
            assert_eq!(from_insd.start_1based, from_genbank.start_1based);
            assert_eq!(from_insd.end_1based, from_genbank.end_1based);
            assert_eq!(from_insd.strand, from_genbank.strand);
        }
    }

    #[test]
    fn test_normalize_genbank_biotypes_for_helper_vectors() {
        let mut attrs = HashMap::new();
        attrs.insert("label".to_string(), "5' LTR".to_string());
        assert_eq!(
            normalize_genbank_feature_biotype("misc_feature", &attrs).as_deref(),
            Some("ltr")
        );

        attrs.insert("label".to_string(), "AAV ITR left".to_string());
        assert_eq!(
            normalize_genbank_feature_biotype("misc_feature", &attrs).as_deref(),
            Some("itr")
        );

        attrs.insert("label".to_string(), "pUC ori".to_string());
        assert_eq!(
            normalize_genbank_feature_biotype("misc_feature", &attrs).as_deref(),
            Some("origin_of_replication")
        );

        attrs.insert("label".to_string(), "CMV promoter".to_string());
        assert_eq!(
            normalize_genbank_feature_biotype("misc_feature", &attrs).as_deref(),
            Some("promoter")
        );
    }

    #[test]
    fn test_source_plan_reports_local_ncbi_and_genbank_types() {
        let td = tempdir().unwrap();
        let root = td.path();
        let local_seq = root.join("local.fa");
        let local_ann = root.join("local.gff3");
        fs::write(&local_seq, ">chr1\nACGT\n").unwrap();
        fs::write(&local_ann, "##gff-version 3\n").unwrap();
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "LocalGenome": {{
    "sequence_local": {},
    "annotations_local": {}
  }},
  "AssemblyGenome": {{
    "ncbi_assembly_accession": "GCF_000005845.2",
    "ncbi_assembly_name": "ASM584v2"
  }},
  "GenbankGenome": {{
    "genbank_accession": "L09137"
  }}
}}"#,
            serde_json::json!(local_seq),
            serde_json::json!(local_ann)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let local = catalog.source_plan("LocalGenome", None).unwrap();
        assert_eq!(local.sequence_source_type, "local");
        assert_eq!(local.annotation_source_type, "local");
        let assembly = catalog.source_plan("AssemblyGenome", None).unwrap();
        assert_eq!(assembly.sequence_source_type, "ncbi_assembly");
        assert_eq!(assembly.annotation_source_type, "ncbi_assembly");
        let gb = catalog.source_plan("GenbankGenome", None).unwrap();
        assert_eq!(gb.sequence_source_type, "genbank_accession");
        assert_eq!(gb.annotation_source_type, "genbank_accession");
    }

    #[test]
    fn test_source_plan_uses_catalog_molecular_mass_when_provided() {
        let td = tempdir().unwrap();
        let root = td.path();
        let local_seq = root.join("helper.fa");
        let local_ann = root.join("helper.gff3");
        fs::write(&local_seq, ">chrH\nACGT\n").unwrap();
        fs::write(&local_ann, "##gff-version 3\n").unwrap();
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "HelperMassKnown": {{
    "sequence_local": {},
    "annotations_local": {},
    "nucleotide_length_bp": 5000,
    "molecular_mass_da": 3089836.04
  }}
}}"#,
            serde_json::json!(local_seq),
            serde_json::json!(local_ann)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let plan = catalog.source_plan("HelperMassKnown", None).unwrap();
        assert_eq!(plan.nucleotide_length_bp, Some(5000));
        assert_eq!(plan.molecular_mass_da, Some(3_089_836.04));
        assert_eq!(plan.molecular_mass_source.as_deref(), Some("catalog"));
    }

    #[test]
    fn test_source_plan_estimates_mass_from_catalog_nucleotide_length() {
        let td = tempdir().unwrap();
        let root = td.path();
        let local_seq = root.join("helper.fa");
        let local_ann = root.join("helper.gff3");
        fs::write(&local_seq, ">chrH\nACGT\n").unwrap();
        fs::write(&local_ann, "##gff-version 3\n").unwrap();
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "HelperMassEstimated": {{
    "sequence_local": {},
    "annotations_local": {},
    "nucleotide_length_bp": 2686
  }}
}}"#,
            serde_json::json!(local_seq),
            serde_json::json!(local_ann)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let plan = catalog.source_plan("HelperMassEstimated", None).unwrap();
        assert_eq!(plan.nucleotide_length_bp, Some(2686));
        let expected = estimate_double_stranded_dna_mass_da(2686).unwrap();
        let observed = plan.molecular_mass_da.unwrap();
        assert!((observed - expected).abs() < 1e-6);
        assert_eq!(
            plan.molecular_mass_source.as_deref(),
            Some("estimated_from_nucleotide_length")
        );
    }

    #[test]
    fn test_source_plan_estimates_mass_from_prepared_sequence_length() {
        let td = tempdir().unwrap();
        let root = td.path();
        let local_seq = root.join("toy.fa");
        let local_ann = root.join("toy.gtf");
        fs::write(&local_seq, ">chr1\nACGTACGTACGT\n").unwrap();
        fs::write(
            &local_ann,
            "chr1\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"G1\"; gene_name \"G1\";\n",
        )
        .unwrap();
        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "PreparedHelper": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(local_seq),
            serde_json::json!(local_ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog
            .prepare_genome_once("PreparedHelper")
            .expect("prepare should succeed");
        let plan = catalog.source_plan("PreparedHelper", None).unwrap();
        assert_eq!(plan.nucleotide_length_bp, Some(12));
        let expected = estimate_double_stranded_dna_mass_da(12).unwrap();
        let observed = plan.molecular_mass_da.unwrap();
        assert!((observed - expected).abs() < 1e-6);
        assert_eq!(
            plan.molecular_mass_source.as_deref(),
            Some("estimated_from_nucleotide_length")
        );
    }

    #[test]
    fn test_catalog_validation_rejects_invalid_length_and_mass_fields() {
        let td = tempdir().unwrap();
        let root = td.path();
        let local_seq = root.join("local.fa");
        let local_ann = root.join("local.gff3");
        fs::write(&local_seq, ">chr1\nACGT\n").unwrap();
        fs::write(&local_ann, "##gff-version 3\n").unwrap();
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "BadLength": {{
    "sequence_local": {},
    "annotations_local": {},
    "nucleotide_length_bp": 0
  }},
  "BadMass": {{
    "sequence_local": {},
    "annotations_local": {},
    "molecular_mass_da": -3.0
  }}
}}"#,
            serde_json::json!(local_seq),
            serde_json::json!(local_ann),
            serde_json::json!(local_seq),
            serde_json::json!(local_ann)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let err = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect_err("catalog validation should fail");
        assert!(err.contains("BadLength"));
        assert!(err.contains("'nucleotide_length_bp' must be a positive integer"));
        assert!(err.contains("BadMass"));
        assert!(err.contains("'molecular_mass_da' must be a finite positive number"));
    }

    #[test]
    fn test_parse_latest_release_from_listing_uses_release_1xx_pattern() {
        let listing = r#"
            <a href="release-109/">release-109/</a>
            <a href="release-115/">release-115/</a>
            <a href="release-116/">release-116/</a>
            <a href="release-210/">release-210/</a>
        "#;
        assert_eq!(
            parse_latest_release_from_listing(listing, r"release-1[1-9][0-9]"),
            Some(116)
        );
    }

    #[test]
    fn test_ensembl_listing_and_download_urls_use_published_layout() {
        // Synthetic template; URLs follow the public Ensembl layout checked on 2026-09-14.
        for (collection, root, releases) in [
            (
                "vertebrates",
                "https://ftp.ensembl.org/pub/",
                vec![115, 116, 117],
            ),
            (
                "metazoa",
                "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/",
                vec![61, 62],
            ),
        ] {
            let template = EnsemblCatalogTemplate {
                provider: "ensembl".into(),
                collection: collection.into(),
                species_dir: "test_species".into(),
                file_stem: "Test_species.ASM1".into(),
                release: releases[0],
            };
            assert_eq!(
                current_ensembl_collection_fasta_root_url(collection).unwrap(),
                format!("{root}current/fasta/")
            );
            assert_eq!(
                current_ensembl_collection_gtf_root_url(collection).unwrap(),
                format!("{root}current/gtf/")
            );
            assert_eq!(
                current_ensembl_fasta_listing_url(&template),
                format!("{root}current/fasta/test_species/dna/")
            );
            assert_eq!(
                current_ensembl_gtf_listing_url(&template),
                format!("{root}current/gtf/test_species/")
            );
            for release in releases {
                assert_eq!(
                    ensembl_release_fasta_url(
                        &template,
                        release,
                        "Test_species.ASM1.dna_sm.toplevel.fa.gz"
                    ),
                    format!(
                        "{root}release-{release}/fasta/test_species/dna/Test_species.ASM1.dna_sm.toplevel.fa.gz"
                    )
                );
                assert_eq!(
                    ensembl_release_gtf_url(&template, release, "Test_species.ASM1.gtf.gz"),
                    format!("{root}release-{release}/gtf/test_species/Test_species.ASM1.gtf.gz")
                );
            }
        }
    }

    #[test]
    fn test_discover_ensembl_installable_genomes_intersects_current_species_dirs() {
        let fetch = |url: &str| -> Result<String, String> {
            match url {
                "https://ftp.ensembl.org/pub/" => {
                    Ok(r#"<a href="release-115/">release-115/</a><a href="release-116/">release-116/</a>"#.to_string())
                }
                "https://ftp.ensembl.org/pub/current/fasta/" => Ok(
                    r#"<a href="../">../</a><a href="danio_rerio/">danio_rerio/</a><a href="mus_musculus/">mus_musculus/</a>"#
                        .to_string(),
                ),
                "https://ftp.ensembl.org/pub/current/gtf/" => Ok(
                    r#"<a href="../">../</a><a href="homo_sapiens/">homo_sapiens/</a><a href="mus_musculus/">mus_musculus/</a>"#
                        .to_string(),
                ),
                "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/" => {
                    Ok(r#"<a href="release-60/">release-60/</a><a href="release-61/">release-61/</a>"#.to_string())
                }
                "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/current/fasta/" => Ok(
                    r#"<a href="../">../</a><a href="caenorhabditis_elegans/">caenorhabditis_elegans/</a><a href="drosophila_melanogaster/">drosophila_melanogaster/</a>"#
                        .to_string(),
                ),
                "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/current/gtf/" => Ok(
                    r#"<a href="../">../</a><a href="caenorhabditis_elegans/">caenorhabditis_elegans/</a>"#
                        .to_string(),
                ),
                other => Err(format!("unexpected url: {other}")),
            }
        };

        let discovery =
            discover_ensembl_installable_genomes_with_fetcher(Some("all"), None, &fetch)
                .expect("discover installable genomes");
        assert_eq!(discovery.collection_filter, "all");
        assert_eq!(
            discovery.availability_basis,
            "current/fasta + current/gtf species-directory intersection"
        );
        assert_eq!(
            discovery
                .collection_latest_releases
                .get("vertebrates")
                .copied(),
            Some(116)
        );
        assert_eq!(
            discovery.collection_latest_releases.get("metazoa").copied(),
            Some(61)
        );
        assert_eq!(discovery.candidates.len(), 2);
        let mouse = discovery
            .candidates
            .iter()
            .find(|row| row.species_dir == "mus_musculus")
            .unwrap();
        assert_eq!(
            mouse.current_fasta_listing_url,
            "https://ftp.ensembl.org/pub/current/fasta/mus_musculus/dna/"
        );
        assert_eq!(
            mouse.current_gtf_listing_url,
            "https://ftp.ensembl.org/pub/current/gtf/mus_musculus/"
        );
        assert!(discovery.candidates.iter().any(|candidate| {
            candidate.collection == "vertebrates"
                && candidate.species_dir == "mus_musculus"
                && candidate.display_name == "Mus Musculus"
        }));
        assert!(discovery.candidates.iter().any(|candidate| {
            candidate.collection == "metazoa"
                && candidate.species_dir == "caenorhabditis_elegans"
                && candidate.display_name == "Caenorhabditis Elegans"
        }));

        let filtered = discover_ensembl_installable_genomes_with_fetcher(
            Some("metazoa"),
            Some("elegans"),
            &fetch,
        )
        .expect("filtered discovery");
        assert_eq!(filtered.candidates.len(), 1);
        assert_eq!(filtered.candidates[0].species_dir, "caenorhabditis_elegans");
    }

    #[test]
    fn test_apply_ensembl_catalog_updates_adds_newer_pinned_release_and_keeps_old_entry() {
        let td = tempdir().unwrap();
        let root = td.path();
        let catalog_path = root.join("catalog.json");
        fs::write(
            &catalog_path,
            r#"{
  "Mouse GRCm39 Ensembl 115": {
    "description": "Mouse GRCm39 Ensembl 115",
    "sequence_remote": "https://ftp.ensembl.org/pub/release-115/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz",
    "annotations_remote": "https://ftp.ensembl.org/pub/release-115/gtf/mus_musculus/Mus_musculus.GRCm39.115.gtf.gz",
    "ensembl_template": {
      "provider": "ensembl",
      "collection": "vertebrates",
      "species_dir": "mus_musculus",
      "file_stem": "Mus_musculus.GRCm39",
      "release": 115
    }
  }
}"#,
        )
        .unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let fetch = |url: &str| -> Result<String, String> {
            match url {
                "https://ftp.ensembl.org/pub/" => Ok(
                    r#"<a href="release-115/">release-115/</a><a href="release-116/">release-116/</a>"#
                        .to_string(),
                ),
                "https://ftp.ensembl.org/pub/current/fasta/mus_musculus/dna/" => Ok(
                    r#"<a href="Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz">fasta</a>"#
                        .to_string(),
                ),
                "https://ftp.ensembl.org/pub/current/gtf/mus_musculus/" => Ok(
                    r#"<a href="Mus_musculus.GRCm39.116.gtf.gz">gtf</a>"#.to_string(),
                ),
                other => Err(format!("unexpected url: {other}")),
            }
        };

        let preview = catalog
            .preview_ensembl_catalog_updates_with_fetcher(&fetch)
            .unwrap();
        assert_eq!(preview.updates.len(), 1);
        assert_eq!(
            preview.updates[0].source_genome_id,
            "Mouse GRCm39 Ensembl 115"
        );
        assert_eq!(
            preview.updates[0].target_genome_id,
            "Mouse GRCm39 Ensembl 116"
        );
        assert_eq!(preview.updates[0].action, "add_new_release");
        assert_eq!(
            preview
                .collection_latest_releases
                .get("vertebrates")
                .copied(),
            Some(116)
        );

        let report = catalog
            .apply_ensembl_catalog_updates_with_fetcher(None, &fetch)
            .unwrap();
        assert_eq!(report.updates.len(), 1);

        let rewritten =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let names = rewritten.list_genomes();
        assert!(names.iter().any(|name| name == "Mouse GRCm39 Ensembl 115"));
        assert!(names.iter().any(|name| name == "Mouse GRCm39 Ensembl 116"));
    }

    #[test]
    fn test_apply_ensembl_catalog_updates_refreshes_existing_newest_release_in_place() {
        let td = tempdir().unwrap();
        let root = td.path();
        let catalog_path = root.join("catalog.json");
        fs::write(
            &catalog_path,
            r#"{
  "Mouse GRCm39 Ensembl 116": {
    "description": "Mouse GRCm39 Ensembl 116",
    "sequence_remote": "https://stale.example/mouse.fa.gz",
    "annotations_remote": "https://stale.example/mouse.gtf.gz",
    "ensembl_template": {
      "provider": "ensembl",
      "collection": "vertebrates",
      "species_dir": "mus_musculus",
      "file_stem": "Mus_musculus.GRCm39",
      "release": 116
    }
  }
}"#,
        )
        .unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let fetch = |url: &str| -> Result<String, String> {
            match url {
                "https://ftp.ensembl.org/pub/" => Ok(
                    r#"<a href="release-115/">release-115/</a><a href="release-116/">release-116/</a>"#
                        .to_string(),
                ),
                "https://ftp.ensembl.org/pub/current/fasta/mus_musculus/dna/" => Ok(
                    r#"<a href="Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz">fasta</a>"#
                        .to_string(),
                ),
                "https://ftp.ensembl.org/pub/current/gtf/mus_musculus/" => Ok(
                    r#"<a href="Mus_musculus.GRCm39.116.gtf.gz">gtf</a>"#.to_string(),
                ),
                other => Err(format!("unexpected url: {other}")),
            }
        };

        let preview = catalog
            .preview_ensembl_catalog_updates_with_fetcher(&fetch)
            .unwrap();
        assert_eq!(preview.updates.len(), 1);
        assert_eq!(preview.updates[0].action, "refresh_existing_release");
        assert_eq!(
            preview.updates[0].target_genome_id,
            "Mouse GRCm39 Ensembl 116"
        );

        catalog
            .apply_ensembl_catalog_updates_with_fetcher(None, &fetch)
            .unwrap();
        let text = fs::read_to_string(&catalog_path).unwrap();
        assert!(text.contains(
            "release-116/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz"
        ));
        assert!(text.contains("release-116/gtf/mus_musculus/Mus_musculus.GRCm39.116.gtf.gz"));
    }

    #[test]
    fn test_preview_ensembl_catalog_updates_supports_metazoa_templates() {
        let td = tempdir().unwrap();
        let root = td.path();
        let catalog_path = root.join("catalog.json");
        fs::write(
            &catalog_path,
            r#"{
  "Drosophila melanogaster BDGP6.54 Ensembl Metazoa 61": {
    "description": "Drosophila melanogaster BDGP6.54 Ensembl Metazoa 61",
    "sequence_remote": "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/release-61/fasta/drosophila_melanogaster/dna/Drosophila_melanogaster.BDGP6.54.dna_sm.toplevel.fa.gz",
    "annotations_remote": "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/release-61/gtf/drosophila_melanogaster/Drosophila_melanogaster.BDGP6.54.61.gtf.gz",
    "ensembl_template": {
      "provider": "ensembl",
      "collection": "metazoa",
      "species_dir": "drosophila_melanogaster",
      "file_stem": "Drosophila_melanogaster.BDGP6.54",
      "release": 61
    }
  }
}"#,
        )
        .unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let fetch = |url: &str| -> Result<String, String> {
            match url {
                "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/" => Ok(
                    r#"<a href="release-61/">release-61/</a><a href="release-62/">release-62/</a>"#
                        .to_string(),
                ),
                "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/current/fasta/drosophila_melanogaster/dna/" => Ok(
                    r#"<a href="Drosophila_melanogaster.BDGP6.54.dna_sm.toplevel.fa.gz">fasta</a>"#
                        .to_string(),
                ),
                "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/current/gtf/drosophila_melanogaster/" => Ok(
                    r#"<a href="Drosophila_melanogaster.BDGP6.54.62.gtf.gz">gtf</a>"#
                        .to_string(),
                ),
                other => Err(format!("unexpected url: {other}")),
            }
        };

        let preview = catalog
            .preview_ensembl_catalog_updates_with_fetcher(&fetch)
            .unwrap();
        assert_eq!(preview.updates.len(), 1);
        assert_eq!(
            preview.updates[0].target_genome_id,
            "Drosophila melanogaster BDGP6.54 Ensembl Metazoa 62"
        );
        assert_eq!(
            preview.collection_latest_releases.get("metazoa").copied(),
            Some(62)
        );
    }

    #[test]
    fn test_apply_ensembl_catalog_updates_requires_output_copy_for_unwritable_catalog() {
        let td = tempdir().unwrap();
        let root = td.path();
        let catalog_path = root.join("catalog.json");
        fs::write(
            &catalog_path,
            r#"{
  "Mouse GRCm39 Ensembl 115": {
    "description": "Mouse GRCm39 Ensembl 115",
    "sequence_remote": "https://ftp.ensembl.org/pub/release-115/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz",
    "annotations_remote": "https://ftp.ensembl.org/pub/release-115/gtf/mus_musculus/Mus_musculus.GRCm39.115.gtf.gz",
    "ensembl_template": {
      "provider": "ensembl",
      "collection": "vertebrates",
      "species_dir": "mus_musculus",
      "file_stem": "Mus_musculus.GRCm39",
      "release": 115
    }
  }
}"#,
        )
        .unwrap();
        let original_permissions = fs::metadata(&catalog_path).unwrap().permissions();
        let mut readonly_permissions = original_permissions.clone();
        readonly_permissions.set_readonly(true);
        fs::set_permissions(&catalog_path, readonly_permissions).unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let fetch = |url: &str| -> Result<String, String> {
            match url {
                "https://ftp.ensembl.org/pub/" => Ok(
                    r#"<a href="release-115/">release-115/</a><a href="release-116/">release-116/</a>"#
                        .to_string(),
                ),
                "https://ftp.ensembl.org/pub/current/fasta/mus_musculus/dna/" => Ok(
                    r#"<a href="Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz">fasta</a>"#
                        .to_string(),
                ),
                "https://ftp.ensembl.org/pub/current/gtf/mus_musculus/" => Ok(
                    r#"<a href="Mus_musculus.GRCm39.116.gtf.gz">gtf</a>"#.to_string(),
                ),
                other => Err(format!("unexpected url: {other}")),
            }
        };

        let result = catalog.apply_ensembl_catalog_updates_with_fetcher(None, &fetch);
        let output_catalog_path = root.join("catalog.updated.json");
        let copy_result = catalog.apply_ensembl_catalog_updates_with_fetcher(
            Some(output_catalog_path.to_string_lossy().as_ref()),
            &fetch,
        );
        // Restore before asserting so Windows can clean up the fixture even
        // when the write guard regresses.
        fs::set_permissions(&catalog_path, original_permissions).unwrap();
        assert!(
            result
                .unwrap_err()
                .contains("save an updated catalog copy first")
        );
        let report = copy_result.unwrap();
        assert_eq!(
            report.output_catalog_path,
            output_catalog_path.display().to_string()
        );
        assert!(output_catalog_path.exists());
    }

    #[test]
    fn test_ensembl_quick_install_updates_single_file_catalog_in_place() {
        let td = tempdir().unwrap();
        let root = td.path();
        let catalog_path = root.join("catalog.json");
        fs::write(
            &catalog_path,
            r#"{
  "Mouse GRCm39 Ensembl 115": {
    "description": "Mouse GRCm39 Ensembl 115",
    "sequence_remote": "https://ftp.ensembl.org/pub/release-115/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz",
    "annotations_remote": "https://ftp.ensembl.org/pub/release-115/gtf/mus_musculus/Mus_musculus.GRCm39.115.gtf.gz",
    "ensembl_template": {
      "provider": "ensembl",
      "collection": "vertebrates",
      "species_dir": "mus_musculus",
      "file_stem": "Mus_musculus.GRCm39",
      "release": 115
    }
  }
}"#,
        )
        .unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let fetch = |url: &str| -> Result<String, String> {
            match url {
                "https://ftp.ensembl.org/pub/current/fasta/mus_musculus/dna/" => Ok(
                    r#"<a href="Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz">fasta</a>"#.to_string(),
                ),
                "https://ftp.ensembl.org/pub/current/gtf/mus_musculus/" => {
                    Ok(r#"<a href="Mus_musculus.GRCm39.116.gtf.gz">gtf</a>"#.to_string())
                }
                other => Err(format!("unexpected url: {other}")),
            }
        };

        let preview = catalog
            .preview_ensembl_quick_install_with_fetcher(
                false,
                "vertebrates",
                "mus_musculus",
                None,
                None,
                &fetch,
            )
            .unwrap();
        assert_eq!(preview.catalog_write_mode, "full_catalog");
        assert_eq!(preview.catalog_entry_action, "add_new_entry");
        assert_eq!(preview.genome_id, "Mus Musculus GRCm39 Ensembl 116");
        assert_eq!(
            preview.sequence_remote,
            "https://ftp.ensembl.org/pub/release-116/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz"
        );
        assert_eq!(
            preview.annotations_remote,
            "https://ftp.ensembl.org/pub/release-116/gtf/mus_musculus/Mus_musculus.GRCm39.116.gtf.gz"
        );

        let report = catalog
            .apply_ensembl_quick_install_with_fetcher(
                false,
                "vertebrates",
                "mus_musculus",
                None,
                None,
                &fetch,
            )
            .unwrap();
        assert!(report.wrote_catalog);
        let rewritten =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let names = rewritten.list_genomes();
        assert!(names.iter().any(|name| name == "Mouse GRCm39 Ensembl 115"));
        assert!(
            names
                .iter()
                .any(|name| name == "Mus Musculus GRCm39 Ensembl 116")
        );
    }

    #[test]
    fn test_ensembl_quick_install_writes_overlay_entry_without_copying_discovery_catalog() {
        let td = tempdir().unwrap();
        let root = td.path();
        let overlay_path = root.join("genomes_overlay.json");
        let mut entries = HashMap::new();
        entries.insert(
            "Human GRCh38 Ensembl 113".to_string(),
            GenomeCatalogEntry {
                description: Some("Human GRCh38 Ensembl 113".to_string()),
                sequence_remote: Some("https://example.invalid/human.fa.gz".to_string()),
                annotations_remote: Some("https://example.invalid/human.gtf.gz".to_string()),
                ..GenomeCatalogEntry::default()
            },
        );
        let catalog = GenomeCatalog {
            entries,
            catalog_base_dir: root.to_path_buf(),
            catalog_path: None,
            catalog_origin_label: default_catalog_discovery_label(false).to_string(),
            helper_semantics_vocabulary: HelperConstructVocabularyIndex::default(),
        };
        let fetch = |url: &str| -> Result<String, String> {
            match url {
                "https://ftp.ensembl.org/pub/current/fasta/mus_musculus/dna/" => Ok(
                    r#"<a href="Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz">fasta</a>"#.to_string(),
                ),
                "https://ftp.ensembl.org/pub/current/gtf/mus_musculus/" => {
                    Ok(r#"<a href="Mus_musculus.GRCm39.116.gtf.gz">gtf</a>"#.to_string())
                }
                other => Err(format!("unexpected url: {other}")),
            }
        };

        let preview = catalog
            .preview_ensembl_quick_install_with_fetcher(
                false,
                "vertebrates",
                "mus_musculus",
                Some(overlay_path.to_string_lossy().as_ref()),
                None,
                &fetch,
            )
            .unwrap();
        assert_eq!(preview.catalog_write_mode, "overlay_entry");

        catalog
            .apply_ensembl_quick_install_with_fetcher(
                false,
                "vertebrates",
                "mus_musculus",
                Some(overlay_path.to_string_lossy().as_ref()),
                None,
                &fetch,
            )
            .unwrap();
        let written: HashMap<String, GenomeCatalogEntry> =
            serde_json::from_str(&fs::read_to_string(&overlay_path).unwrap()).unwrap();
        assert_eq!(written.len(), 1);
        assert!(written.contains_key("Mus Musculus GRCm39 Ensembl 116"));
        assert!(!written.contains_key("Human GRCh38 Ensembl 113"));
    }

    #[test]
    fn test_ensembl_quick_install_overlay_rejects_duplicate_base_catalog_id() {
        let td = tempdir().unwrap();
        let root = td.path();
        let overlay_path = root.join("genomes_overlay.json");
        let mut entries = HashMap::new();
        entries.insert(
            "Mouse GRCm39 Ensembl 116".to_string(),
            GenomeCatalogEntry {
                description: Some("Mouse GRCm39 Ensembl 116".to_string()),
                sequence_remote: Some("https://example.invalid/old.fa.gz".to_string()),
                annotations_remote: Some("https://example.invalid/old.gtf.gz".to_string()),
                ..GenomeCatalogEntry::default()
            },
        );
        let catalog = GenomeCatalog {
            entries,
            catalog_base_dir: root.to_path_buf(),
            catalog_path: None,
            catalog_origin_label: default_catalog_discovery_label(false).to_string(),
            helper_semantics_vocabulary: HelperConstructVocabularyIndex::default(),
        };
        let fetch = |url: &str| -> Result<String, String> {
            match url {
                "https://ftp.ensembl.org/pub/current/fasta/mus_musculus/dna/" => Ok(
                    r#"<a href="Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz">fasta</a>"#.to_string(),
                ),
                "https://ftp.ensembl.org/pub/current/gtf/mus_musculus/" => {
                    Ok(r#"<a href="Mus_musculus.GRCm39.116.gtf.gz">gtf</a>"#.to_string())
                }
                other => Err(format!("unexpected url: {other}")),
            }
        };

        let err = catalog
            .preview_ensembl_quick_install_with_fetcher(
                false,
                "vertebrates",
                "mus_musculus",
                Some(overlay_path.to_string_lossy().as_ref()),
                Some("Mouse GRCm39 Ensembl 116"),
                &fetch,
            )
            .unwrap_err();
        assert!(err.contains("duplicate id"));
    }

    #[test]
    fn test_helper_ensembl_quick_install_uses_helper_cache_dir_for_explicit_catalog() {
        let td = tempdir().unwrap();
        let catalog_path = td.path().join("catalog.json");
        fs::write(&catalog_path, "{}").unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let fetch = |url: &str| -> Result<String, String> {
            match url {
                "https://ftp.ensembl.org/pub/current/fasta/mus_musculus/dna/" => Ok(
                    r#"<a href="Mus_musculus.GRCm39.dna_sm.toplevel.fa.gz">fasta</a>"#.to_string(),
                ),
                "https://ftp.ensembl.org/pub/current/gtf/mus_musculus/" => {
                    Ok(r#"<a href="Mus_musculus.GRCm39.116.gtf.gz">gtf</a>"#.to_string())
                }
                other => Err(format!("unexpected url: {other}")),
            }
        };

        catalog
            .apply_ensembl_quick_install_with_fetcher(
                true,
                "vertebrates",
                "mus_musculus",
                None,
                None,
                &fetch,
            )
            .unwrap();
        let written =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let entry = written.entry("Mus Musculus GRCm39 Ensembl 116").unwrap();
        assert_eq!(
            entry.cache_dir.as_deref(),
            Some(DEFAULT_HELPER_GENOME_CACHE_DIR)
        );
    }

    #[test]
    fn test_remove_prepared_genome_install_removes_only_selected_install_dir() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyA": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }},
  "ToyB": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir),
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyA").unwrap();
        catalog.prepare_genome_once("ToyB").unwrap();

        let report = catalog
            .remove_prepared_genome_install("ToyA", None)
            .unwrap();
        assert!(report.removed);
        assert!(!cache_dir.join("toya").exists());
        assert!(cache_dir.join("toyb").exists());
    }

    #[test]
    fn test_remove_catalog_entry_keeps_prepared_cache_untouched() {
        let td = tempdir().unwrap();
        let root = td.path();
        let fasta = root.join("toy.fa");
        let ann = root.join("toy.gtf");
        fs::write(&fasta, ">chr1\nACGTACGT\n").unwrap();
        fs::write(
            &ann,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .unwrap();

        let cache_dir = root.join("cache");
        let catalog_path = root.join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "ToyA": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }},
  "ToyB": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir),
            serde_json::json!(fasta),
            serde_json::json!(ann),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).unwrap();
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let _guard = EnvVarGuard::set(
            MAKEBLASTDB_ENV_BIN,
            "__gentle_makeblastdb_missing_for_test__",
        );
        catalog.prepare_genome_once("ToyA").unwrap();
        let install_dir = cache_dir.join("toya");
        assert!(install_dir.exists());

        let report = catalog.remove_catalog_entry("ToyA", None).unwrap();
        assert!(report.removed);
        let reloaded =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let names = reloaded.list_genomes();
        assert!(!names.iter().any(|name| name == "ToyA"));
        assert!(names.iter().any(|name| name == "ToyB"));
        assert!(
            install_dir.exists(),
            "prepared cache should remain until Remove Prepared is requested explicitly"
        );
    }

    #[test]
    fn test_inspect_prepared_cache_roots_handles_empty_root() {
        let td = tempdir().unwrap();
        let report = inspect_prepared_cache_roots(&[td.path().display().to_string()]).unwrap();
        assert_eq!(report.schema, "gentle.prepared_cache_inspection.v1");
        assert_eq!(report.entry_count, 0);
        assert!(report.entries.is_empty());
    }

    #[test]
    fn test_inspect_prepared_cache_roots_reports_manifest_backed_install() {
        let td = tempdir().unwrap();
        let root = td.path().join("cache");
        let (_install_dir, _blast_prefix) = write_prepared_cache_install(&root, "ToyGenome");
        let report = inspect_prepared_cache_roots(&[root.display().to_string()]).unwrap();
        assert_eq!(report.entry_count, 1);
        let entry = &report.entries[0];
        assert_eq!(
            entry.classification,
            PreparedCacheEntryKind::PreparedInstall
        );
        assert_eq!(entry.entry_id, "ToyGenome");
        assert!(
            entry
                .artifact_stats
                .iter()
                .any(|stat| stat.group == PreparedCacheArtifactGroup::CachedSources)
        );
        assert!(
            entry
                .artifact_stats
                .iter()
                .any(|stat| stat.group == PreparedCacheArtifactGroup::DerivedIndexes)
        );
        assert!(
            entry
                .artifact_stats
                .iter()
                .any(|stat| stat.group == PreparedCacheArtifactGroup::BlastDb)
        );
    }

    #[cfg(unix)]
    #[test]
    fn blast_database_inspection_reports_component_identity_and_detects_replacement() {
        let _lock = genbank_env_lock()
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        let td = tempdir().unwrap();
        let root = td.path().join("cache");
        let (install_dir, blast_prefix) = write_prepared_cache_install(&root, "ToyGenome");
        let catalog_path = td.path().join("catalog.json");
        fs::write(
            &catalog_path,
            format!(
                r#"{{
  "ToyGenome": {{
    "description": "synthetic BLAST inspection fixture",
    "ncbi_assembly_accession": "GCF_TEST.1",
    "ncbi_assembly_name": "ToyAssembly1",
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
                serde_json::json!(install_dir.join("sequence.fa")),
                serde_json::json!(install_dir.join("annotation.gtf")),
                serde_json::json!(root)
            ),
        )
        .unwrap();
        let blastdbcmd = td.path().join("blastdbcmd.sh");
        fs::write(
            &blastdbcmd,
            "#!/bin/sh\nif [ \"$1\" = '-version' ]; then echo 'blastdbcmd: 2.17.0+'; exit 0; fi\nif [ \"$1\" = '-db' ] && [ \"$3\" = '-info' ]; then printf 'Database: synthetic\\nBLASTDB Version: 5\\n\\t706 sequences; 3,291,585,349 total letters\\n'; exit 0; fi\nexit 2\n",
        )
        .unwrap();
        let mut permissions = fs::metadata(&blastdbcmd).unwrap().permissions();
        permissions.set_mode(0o755);
        fs::set_permissions(&blastdbcmd, permissions).unwrap();
        let _blastdbcmd =
            EnvVarGuard::set(BLASTDBCMD_ENV_BIN, blastdbcmd.to_string_lossy().as_ref());
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let first = catalog
            .inspect_blast_database("ToyGenome", None)
            .unwrap()
            .expect("BLAST inspection");
        assert_eq!(first.schema, BLAST_DATABASE_INSPECTION_SCHEMA);
        assert_eq!(first.index_kind, BlastDatabaseIndexKind::GenomicDna);
        assert_eq!(first.source_assembly.as_deref(), Some("GCF_TEST.1"));
        assert_eq!(first.blast_database_version.as_deref(), Some("5"));
        assert_eq!(first.sequence_count, Some(706));
        assert_eq!(first.total_bases, Some(3_291_585_349));
        assert_eq!(first.validation_status, "valid");
        assert!(first.content_fingerprint.is_some());
        assert!(
            first
                .compatible_operations
                .iter()
                .any(|operation| operation == "primers specificity")
        );

        fs::write(blast_prefix.with_extension("nsq"), "replacement").unwrap();
        let replaced = catalog
            .inspect_blast_database("ToyGenome", None)
            .unwrap()
            .expect("replacement BLAST inspection");
        assert_ne!(first.content_fingerprint, replaced.content_fingerprint);
        assert!(is_blast_index_suffix("00.nsq"));
        assert!(is_blast_index_suffix("17.nhr"));
    }

    #[test]
    fn test_inspect_prepared_cache_roots_reports_orphaned_remnants() {
        let td = tempdir().unwrap();
        let orphan_dir = td.path().join("cache").join("orphaned");
        fs::create_dir_all(orphan_dir.join("blastdb")).unwrap();
        fs::write(orphan_dir.join("sequence.fa"), ">chr1\nACGT\n").unwrap();
        fs::write(orphan_dir.join("genes.json"), "[]").unwrap();
        fs::write(orphan_dir.join("blastdb").join("genome.nhr"), "nhr").unwrap();
        let report =
            inspect_prepared_cache_roots(&[td.path().join("cache").display().to_string()]).unwrap();
        assert_eq!(report.entry_count, 1);
        assert_eq!(
            report.entries[0].classification,
            PreparedCacheEntryKind::OrphanedRemnant
        );
    }

    #[test]
    fn test_clear_prepared_cache_blast_db_only_preserves_sources_and_indexes() {
        let td = tempdir().unwrap();
        let root = td.path().join("cache");
        let (install_dir, blast_prefix) = write_prepared_cache_install(&root, "ToyGenome");
        let request = PreparedCacheCleanupRequest {
            mode: PreparedCacheCleanupMode::BlastDbOnly,
            cache_roots: vec![root.display().to_string()],
            prepared_ids: vec!["ToyGenome".to_string()],
            prepared_paths: vec![],
            include_orphaned_remnants: false,
        };
        let report = clear_prepared_cache_roots(&request).unwrap();
        assert_eq!(report.removed_item_count, 1);
        assert!(!blast_prefix.with_extension("nhr").exists());
        assert!(install_dir.join("sequence.fa").exists());
        assert!(install_dir.join("sequence.fa.fai").exists());
        assert!(install_dir.join("genes.json").exists());
        let manifest = GenomeCatalog::load_manifest(&install_dir.join("manifest.json")).unwrap();
        assert!(manifest.blast_index_executable.is_none());
        assert!(manifest.blast_indexed_at_unix_ms.is_none());
    }

    #[test]
    fn test_clear_prepared_cache_derived_indexes_only_keeps_cached_sources() {
        let td = tempdir().unwrap();
        let root = td.path().join("cache");
        let (install_dir, blast_prefix) = write_prepared_cache_install(&root, "ToyGenome");
        let request = PreparedCacheCleanupRequest {
            mode: PreparedCacheCleanupMode::DerivedIndexesOnly,
            cache_roots: vec![root.display().to_string()],
            prepared_ids: vec!["ToyGenome".to_string()],
            prepared_paths: vec![],
            include_orphaned_remnants: false,
        };
        let report = clear_prepared_cache_roots(&request).unwrap();
        assert_eq!(report.removed_item_count, 1);
        assert!(install_dir.join("sequence.fa").exists());
        assert!(install_dir.join("annotation.gtf").exists());
        assert!(install_dir.join("manifest.json").exists());
        assert!(!install_dir.join("sequence.fa.fai").exists());
        assert!(!install_dir.join("genes.json").exists());
        assert!(!blast_prefix.with_extension("nsq").exists());
    }

    #[test]
    fn test_clear_prepared_cache_selected_installs_removes_only_selected_entry() {
        let td = tempdir().unwrap();
        let root = td.path().join("cache");
        let (toya_dir, _) = write_prepared_cache_install(&root, "ToyA");
        let (toyb_dir, _) = write_prepared_cache_install(&root, "ToyB");
        let request = PreparedCacheCleanupRequest {
            mode: PreparedCacheCleanupMode::SelectedPreparedInstalls,
            cache_roots: vec![root.display().to_string()],
            prepared_ids: vec!["ToyA".to_string()],
            prepared_paths: vec![],
            include_orphaned_remnants: false,
        };
        let report = clear_prepared_cache_roots(&request).unwrap();
        assert_eq!(report.removed_item_count, 1);
        assert!(!toya_dir.exists());
        assert!(toyb_dir.exists());
    }

    #[test]
    fn test_clear_prepared_cache_selected_path_can_target_one_duplicate_id() {
        let td = tempdir().unwrap();
        let root_a = td.path().join("cache_a");
        let root_b = td.path().join("cache_b");
        let (install_a, _) = write_prepared_cache_install(&root_a, "ToyGenome");
        let (install_b, _) = write_prepared_cache_install(&root_b, "ToyGenome");
        let expected_selected_path = std::fs::canonicalize(&install_a)
            .unwrap_or_else(|_| install_a.clone())
            .to_string_lossy()
            .into_owned();
        let request = PreparedCacheCleanupRequest {
            mode: PreparedCacheCleanupMode::SelectedPreparedInstalls,
            cache_roots: vec![root_a.display().to_string(), root_b.display().to_string()],
            prepared_ids: vec![],
            prepared_paths: vec![install_a.display().to_string()],
            include_orphaned_remnants: false,
        };

        let report = clear_prepared_cache_roots(&request).unwrap();

        assert_eq!(report.removed_item_count, 1);
        assert_eq!(report.selected_prepared_ids, Vec::<String>::new());
        assert_eq!(report.selected_prepared_paths.len(), 1);
        assert_eq!(report.selected_prepared_paths[0], expected_selected_path);
        assert!(!install_a.exists());
        assert!(install_b.exists());
    }

    #[test]
    fn test_clear_prepared_cache_all_in_cache_optionally_includes_orphans() {
        let td = tempdir().unwrap();
        let root = td.path().join("cache");
        let (install_dir, _) = write_prepared_cache_install(&root, "ToyGenome");
        let orphan_dir = root.join("orphaned");
        fs::create_dir_all(&orphan_dir).unwrap();
        fs::write(orphan_dir.join("genes.json"), "[]").unwrap();
        let without_orphans = clear_prepared_cache_roots(&PreparedCacheCleanupRequest {
            mode: PreparedCacheCleanupMode::AllPreparedInCache,
            cache_roots: vec![root.display().to_string()],
            prepared_ids: vec![],
            prepared_paths: vec![],
            include_orphaned_remnants: false,
        })
        .unwrap();
        assert_eq!(without_orphans.removed_item_count, 1);
        assert!(!install_dir.exists());
        assert!(orphan_dir.exists());

        let _ = write_prepared_cache_install(&root, "ToyGenomeB");
        let with_orphans = clear_prepared_cache_roots(&PreparedCacheCleanupRequest {
            mode: PreparedCacheCleanupMode::AllPreparedInCache,
            cache_roots: vec![root.display().to_string()],
            prepared_ids: vec![],
            prepared_paths: vec![],
            include_orphaned_remnants: true,
        })
        .unwrap();
        assert!(with_orphans.removed_item_count >= 2);
        assert!(!orphan_dir.exists());
    }

    #[test]
    fn test_repo_assets_genome_catalog_is_valid() {
        let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let catalog_path = root.join("assets").join("genomes.json");
        let catalog =
            GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref()).unwrap();
        let genomes = catalog.list_genomes();
        for expected in [
            "Human GRCh38 Ensembl 113",
            "Human GRCh38 Ensembl 116",
            "Human GRCh38 NCBI RefSeq GCF_000001405.40",
            "Mouse GRCm39 Ensembl 116",
            "Rat GRCr8 Ensembl 115",
            "Danio rerio GRCz11 Ensembl 115",
            "Pan troglodytes Pan_tro_3.0 Ensembl 115",
            "Canis lupus familiaris ROS_Cfam_1.0 Ensembl 115",
            "Drosophila melanogaster BDGP6.54 Ensembl Metazoa 62",
            "Caenorhabditis elegans WBcel235 Ensembl 115",
            "Saccharomyces cerevisiae S288c Ensembl 113",
            "Saccharomyces cerevisiae S288c Ensembl 115",
            "LocalProject",
        ] {
            assert!(
                genomes.iter().any(|id| id == expected),
                "Expected catalog entry '{expected}' missing in assets/genomes.json"
            );
        }

        let local = catalog.source_plan("LocalProject", None).unwrap();
        assert_eq!(local.sequence_source_type, "local");
        assert_eq!(local.annotation_source_type, "local");

        for genome_id in ["Human GRCh38 Ensembl 116", "Mouse GRCm39 Ensembl 116"] {
            let plan = catalog.source_plan(genome_id, None).unwrap();
            for source in [&plan.sequence_source, &plan.annotation_source] {
                assert!(
                    source.starts_with("https://ftp.ensembl.org/pub/release-116/"),
                    "{genome_id} must use Ensembl's standard release-116 tree: {source}"
                );
                assert!(
                    !source.contains("/release-116/vertebrates/"),
                    "{genome_id} uses a nonexistent Ensembl release path: {source}"
                );
            }
        }
    }

    #[test]
    fn test_normalize_blast_task_accepts_and_rejects_expected_values() {
        assert_eq!(
            normalize_blast_task(None).expect("default task"),
            "blastn-short"
        );
        assert_eq!(
            normalize_blast_task(Some(" blastn ")).expect("blastn task"),
            "blastn"
        );
        assert!(normalize_blast_task(Some("megablast")).is_err());
    }

    #[test]
    fn test_is_blast_cancelled_error_matches_prefix() {
        let msg = blast_cancelled_error("test");
        assert!(is_blast_cancelled_error(&msg));
        assert!(!is_blast_cancelled_error("regular blast error"));
    }

    #[test]
    fn test_normalize_blast_query_sequence_validates_and_normalizes() {
        assert_eq!(
            normalize_blast_query_sequence("acgu n").expect("query should normalize"),
            "ACGTN"
        );
        assert!(normalize_blast_query_sequence("").is_err());
        assert!(normalize_blast_query_sequence("ACGT-").is_err());
    }

    #[test]
    fn test_parse_blastn_tabular_hits_reads_expected_columns() {
        let stdout = "query\tsubject1\t99.1\t20\t0\t0\t1\t20\t100\t119\t1e-10\t50.2\t100\n";
        let (hits, warnings) = parse_blastn_tabular_hits(stdout);
        assert!(warnings.is_empty());
        assert_eq!(hits.len(), 1);
        let hit = &hits[0];
        assert_eq!(hit.subject_id, "subject1");
        assert_eq!(hit.identity_percent, 99.1);
        assert_eq!(hit.alignment_length, 20);
        assert_eq!(hit.mismatches, 0);
        assert_eq!(hit.gap_opens, 0);
        assert_eq!(hit.query_start, 1);
        assert_eq!(hit.query_end, 20);
        assert_eq!(hit.subject_start, 100);
        assert_eq!(hit.subject_end, 119);
        assert_eq!(hit.evalue, 1e-10);
        assert_eq!(hit.bit_score, 50.2);
        assert_eq!(hit.query_coverage_percent, Some(100.0));
        assert_eq!(hit.query_length, None);
        assert_eq!(hit.aligned_query, None);
        assert_eq!(hit.aligned_subject, None);
    }

    #[test]
    fn test_parse_blastn_tabular_hits_reads_optional_aligned_strings() {
        let stdout = "query\tsubject1\t95.0\t21\t1\t1\t1\t20\t100\t119\t1e-8\t42\t100\t20\tACGTACGTACGTACGTACGT\tACGTACGTACGTACGTAC-T\n";
        let (hits, warnings) = parse_blastn_tabular_hits(stdout);
        assert!(warnings.is_empty());
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].query_length, Some(20));
        assert_eq!(
            hits[0].aligned_query.as_deref(),
            Some("ACGTACGTACGTACGTACGT")
        );
        assert_eq!(
            hits[0].aligned_subject.as_deref(),
            Some("ACGTACGTACGTACGTAC-T")
        );

        let (hits, warnings) = parse_blastn_tabular_hits(
            "query\tsubject1\t100\t20\t0\t0\t1\t20\t100\t119\t1e-8\t42\t100\t20\tACGT\n",
        );
        assert!(hits.is_empty());
        assert_eq!(warnings.len(), 1);
        assert!(warnings[0].contains("either 13 legacy or at least 16 aligned"));
    }
}
