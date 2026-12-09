//! Exact-match review and batch adoption from a content-bound vendor snapshot.

use super::{
    DNAsequence, EngineError, ErrorCode, FeatureLocationEditStrand, FeatureRecordQualifier,
    GentleEngine,
};
use crate::{
    digest_utils::{sha256_hex_bytes, sha256_prefixed_bytes},
    dna_sequence::preview::SequenceFilePreview,
    feature_record_curation::{annotation_state_fingerprint_sha256, build_simple_feature},
};
use gb_io::seq::{Feature, Location};
#[cfg(any(feature = "desktop-gui", test))]
use gentle_protocol::sequence_file_records::SequenceFileRecordsPreview;
use gentle_protocol::sequence_file_records::{SequenceFileFormat, SequenceFileRecord};
use memchr::memmem::Finder;
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, OpenOptions},
    io::Read,
    path::Path,
};

const MAX_SNAPSHOT_BYTES: u64 = 2 * 1024 * 1024;
const MAX_OBJECT_BYTES: u64 = 2 * 1024 * 1024;
const MAX_TOTAL_BYTES: u64 = 16 * 1024 * 1024;
const MAX_REFERENCES: usize = 32;
const MAX_BASES: usize = 200_000;
const MAX_FEATURES: usize = 512;
const MIN_FEATURE_BP: usize = 12;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Snapshot {
    schema: String,
    vendor: String,
    catalog_url: String,
    manifest_sha256: String,
    entries: Vec<Entry>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Entry {
    collection: String,
    id: String,
    name: String,
    page: String,
    url: String,
    bytes: u64,
    sha256: String,
    object: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct VendorAnnotationSource {
    pub collection: String,
    pub id: String,
    pub name: String,
    pub page: String,
    pub sha256: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CatalogAnnotationProposal<S> {
    pub label: String,
    pub kind: String,
    pub start: usize,
    pub end: usize,
    pub reverse: bool,
    pub sources: Vec<S>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub regulatory_class: Option<String>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub regulatory_class_conflict: bool,
}

impl<S> CatalogAnnotationProposal<S> {
    fn record_regulatory_class(&mut self, feature: &Feature) {
        if self.regulatory_class_conflict {
            return;
        }
        for value in feature.qualifier_values("regulatory_class") {
            let value = value.split_whitespace().collect::<Vec<_>>().join(" ");
            if value.is_empty() {
                continue;
            }
            if let Some(previous) = &self.regulatory_class {
                if !value.eq_ignore_ascii_case(previous) {
                    self.regulatory_class = None;
                    self.regulatory_class_conflict = true;
                    return;
                }
            } else {
                self.regulatory_class = Some(value.to_ascii_lowercase());
            }
        }
    }

    fn build_addition(
        &self,
        notes: impl IntoIterator<Item = String>,
    ) -> Result<Feature, EngineError> {
        let mut qualifiers = vec![FeatureRecordQualifier {
            key: "label".into(),
            value: Some(self.label.clone()),
        }];
        if let Some(class) = &self.regulatory_class {
            qualifiers.push(FeatureRecordQualifier {
                key: "regulatory_class".into(),
                value: Some(class.clone()),
            });
        }
        qualifiers.extend(notes.into_iter().map(|note| FeatureRecordQualifier {
            key: "note".into(),
            value: Some(note),
        }));
        build_simple_feature(
            &self.kind,
            self.start,
            self.end,
            if self.reverse {
                FeatureLocationEditStrand::Reverse
            } else {
                FeatureLocationEditStrand::Forward
            },
            &qualifiers,
        )
    }
}

pub type VendorAnnotationProposal = CatalogAnnotationProposal<VendorAnnotationSource>;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct VendorAnnotationReview {
    pub schema: String,
    pub target_id: String,
    pub vendor: String,
    pub snapshot_sha256: String,
    pub proposals: Vec<VendorAnnotationProposal>,
    pub ambiguous: usize,
    pub unsupported: usize,
    pub already_annotated: usize,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub existing_matches: Vec<VendorAnnotationProposal>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub added_proposal_indices: Vec<usize>,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub review_sha256: String,
    target_sha256: String,
    annotation_sha256: String,
}

/// Recheck the reviewed snapshot and target before appending any selected row.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VendorAnnotationBatchRequest {
    pub seq_id: String,
    pub snapshot_path: String,
    pub expected_snapshot_sha256: String,
    pub expected_target_sha256: String,
    pub expected_annotation_sha256: String,
    pub selected_indices: Vec<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expected_review_sha256: Option<String>,
}

impl VendorAnnotationReview {
    /// Bind one explicit selection to the source and target returned by review.
    pub fn batch_request(
        &self,
        snapshot_path: String,
        selected_indices: Vec<usize>,
    ) -> VendorAnnotationBatchRequest {
        VendorAnnotationBatchRequest {
            seq_id: self.target_id.clone(),
            snapshot_path,
            expected_snapshot_sha256: self.snapshot_sha256.clone(),
            expected_target_sha256: self.target_sha256.clone(),
            expected_annotation_sha256: self.annotation_sha256.clone(),
            selected_indices,
            expected_review_sha256: (!self.review_sha256.is_empty())
                .then(|| self.review_sha256.clone()),
        }
    }

    pub(crate) fn build_proposal(
        &self,
        proposal: &VendorAnnotationProposal,
    ) -> Result<Feature, EngineError> {
        proposal.build_addition(proposal.sources.iter().map(|source| {
            format!("Exact match to {} annotation {}/{}; source SHA-256 {}; catalog snapshot SHA-256 {}", self.vendor, source.collection, source.id, source.sha256, self.snapshot_sha256)
        }))
    }
}

/// One local file and optionally one one-based record, bound to the previewed bytes.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LocalAnnotationReferenceRequest {
    pub path: String,
    pub expected_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub record_number: Option<usize>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct LocalAnnotationSource {
    pub file_name: String,
    pub source_sha256: String,
    pub format: SequenceFileFormat,
    pub record: SequenceFileRecord,
}

pub type LocalAnnotationProposal = CatalogAnnotationProposal<LocalAnnotationSource>;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct LocalAnnotationReview {
    pub schema: String,
    pub target_id: String,
    pub reference: LocalAnnotationSource,
    pub proposals: Vec<LocalAnnotationProposal>,
    pub existing_matches: Vec<LocalAnnotationProposal>,
    pub already_annotated: usize,
    pub ambiguous: usize,
    pub unsupported: usize,
    pub added_proposal_indices: Vec<usize>,
    pub review_sha256: String,
    target_sha256: String,
    annotation_sha256: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LocalAnnotationBatchRequest {
    pub seq_id: String,
    pub reference: LocalAnnotationReferenceRequest,
    pub expected_target_sha256: String,
    pub expected_annotation_sha256: String,
    pub expected_review_sha256: String,
    pub selected_indices: Vec<usize>,
}

impl LocalAnnotationReview {
    pub(crate) fn build_proposal(
        &self,
        proposal: &LocalAnnotationProposal,
    ) -> Result<Feature, EngineError> {
        proposal.build_addition([format!(
            "Exact match to local reference record {}; source {}",
            self.reference.record.record_number, self.reference.source_sha256,
        )])
    }

    pub fn batch_request(
        &self,
        path: String,
        selected_indices: Vec<usize>,
    ) -> LocalAnnotationBatchRequest {
        LocalAnnotationBatchRequest {
            seq_id: self.target_id.clone(),
            reference: LocalAnnotationReferenceRequest {
                path,
                expected_sha256: self.reference.source_sha256.clone(),
                record_number: Some(self.reference.record.record_number),
            },
            expected_target_sha256: self.target_sha256.clone(),
            expected_annotation_sha256: self.annotation_sha256.clone(),
            expected_review_sha256: self.review_sha256.clone(),
            selected_indices,
        }
    }
}

fn invalid(message: impl Into<String>) -> EngineError {
    EngineError::new(ErrorCode::InvalidInput, message)
}

fn is_sha256(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|byte| matches!(byte, b'0'..=b'9' | b'a'..=b'f'))
}

fn bounded_file(path: &Path, max_bytes: u64) -> Result<Vec<u8>, EngineError> {
    let io = |error| {
        EngineError::new(
            ErrorCode::Io,
            format!("Catalog input '{}': {error}", path.display()),
        )
    };
    if !fs::symlink_metadata(path).map_err(io)?.is_file() {
        return Err(invalid("Catalog input must be a regular non-symlink file"));
    }
    let mut options = OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.custom_flags(libc::O_NONBLOCK | libc::O_NOFOLLOW);
    }
    let file = options.open(path).map_err(io)?;
    let metadata = file.metadata().map_err(io)?;
    if !metadata.is_file() || metadata.len() > max_bytes {
        return Err(invalid(
            "Catalog input is not a regular file within the byte limit",
        ));
    }
    let mut bytes = Vec::new();
    file.take(max_bytes + 1)
        .read_to_end(&mut bytes)
        .map_err(io)?;
    if bytes.is_empty() || bytes.len() as u64 > max_bytes {
        return Err(invalid("Empty or oversized catalog input"));
    }
    Ok(bytes)
}

fn object_suffix(entry: &Entry) -> Result<&str, EngineError> {
    let suffix = entry
        .object
        .rsplit_once('.')
        .map(|(_, suffix)| suffix)
        .unwrap_or_default();
    if !is_sha256(&entry.sha256)
        || !["dna", "gb", "gbk", "gbff", "genbank", "embl", "emb"].contains(&suffix)
        || entry.object != format!("objects/{}.{}", entry.sha256, suffix)
        || entry.bytes == 0
        || entry.bytes > MAX_OBJECT_BYTES
    {
        return Err(invalid(
            "Catalog entry has an invalid content-addressed object key or size",
        ));
    }
    Ok(suffix)
}

fn exact_range(feature: &Feature, length: usize) -> Option<(usize, usize, bool)> {
    let (location, reverse) = match &feature.location {
        Location::Complement(inner) => (inner.as_ref(), true),
        location => (location, false),
    };
    let Location::Range((start, before), (end, after)) = location else {
        return None;
    };
    let (start, end) = (usize::try_from(*start).ok()?, usize::try_from(*end).ok()?);
    (!before.0 && !after.0 && start < end && end <= length).then_some((start, end, reverse))
}

fn label(feature: &Feature) -> String {
    ["label", "gene", "product", "locus_tag"]
        .iter()
        .find_map(|key| {
            feature
                .qualifier_values(*key)
                .find(|value| !value.trim().is_empty())
        })
        .map_or_else(|| feature.kind.to_string(), |value| value.trim().to_owned())
}

fn hits(search: &[u8], target_len: usize, pattern: &[u8]) -> Vec<(usize, bool)> {
    if pattern.len() > target_len {
        return vec![];
    }
    let reverse = bio::alphabets::dna::revcomp(pattern);
    let mut result = Vec::with_capacity(2);
    for (needle, flipped) in [(pattern, false), (reverse.as_slice(), true)] {
        let finder = Finder::new(needle);
        let mut offset = 0;
        while let Some(hit) = finder.find(&search[offset..]) {
            let start = offset + hit;
            if start >= target_len {
                break;
            }
            result.push((start, flipped));
            if result.len() == 2 {
                return result;
            }
            offset = start + 1;
        }
    }
    result
}

fn public_https(value: &str) -> bool {
    reqwest::Url::parse(value).is_ok_and(|url| {
        url.scheme() == "https"
            && url.has_host()
            && url.username().is_empty()
            && url.password().is_none()
    })
}

fn validate_annotation_target(target: &DNAsequence) -> Result<(), EngineError> {
    if target.is_empty()
        || target.is_protein_sequence()
        || target.len() > MAX_BASES
        || target.features().len() > 2_000
        || !target
            .forward_bytes()
            .iter()
            .all(|base| b"ACGTRYSWKMBDHVN".contains(&base.to_ascii_uppercase()))
    {
        return Err(invalid(
            "Review requires nucleotide data within 200,000 bases and 2,000 target features",
        ));
    }
    Ok(())
}

fn validate_genbank_lengths(bytes: &[u8]) -> Result<(), EngineError> {
    let text = std::str::from_utf8(bytes).map_err(|_| invalid("GenBank input is not UTF-8"))?;
    // Validate every declaration before the reader can allocate from it.
    for header in text.lines().filter(|line| line.starts_with("LOCUS ")) {
        let fields = header.split_whitespace().collect::<Vec<_>>();
        if !fields.windows(2).any(|pair| {
            pair[1].eq_ignore_ascii_case("bp")
                && pair[0]
                    .parse::<usize>()
                    .is_ok_and(|len| (1..=MAX_BASES).contains(&len))
        }) {
            return Err(invalid(
                "GenBank input needs a bounded LOCUS length for every record",
            ));
        }
    }
    Ok(())
}

type MatchKey = (usize, usize, bool, String);

struct AnnotationMatches<S> {
    search: Vec<u8>,
    proposals: BTreeMap<MatchKey, CatalogAnnotationProposal<S>>,
    existing: BTreeMap<MatchKey, CatalogAnnotationProposal<S>>,
    conflicts: BTreeSet<MatchKey>,
    ambiguous: usize,
    unsupported: usize,
    already_annotated: usize,
}

impl<S: Clone + Eq> AnnotationMatches<S> {
    fn new(target: &DNAsequence) -> Self {
        let mut search = target.forward_bytes().to_ascii_uppercase();
        if target.is_circular() {
            search.extend_from_within(..);
        }
        Self {
            search,
            proposals: BTreeMap::new(),
            existing: BTreeMap::new(),
            conflicts: BTreeSet::new(),
            ambiguous: 0,
            unsupported: 0,
            already_annotated: 0,
        }
    }

    fn scan(&mut self, target: &DNAsequence, source: &DNAsequence, identity: &S) {
        let bases = source.forward_bytes().to_ascii_uppercase();
        for feature in source.features() {
            if feature.kind.eq_ignore_ascii_case("source")
                || feature.kind.eq_ignore_ascii_case("primer_bind")
            {
                continue;
            }
            let Some((lo, hi, reverse)) = exact_range(feature, bases.len()) else {
                self.unsupported += 1;
                continue;
            };
            let pattern = &bases[lo..hi];
            if pattern.len() < MIN_FEATURE_BP || !pattern.iter().all(|base| b"ACGT".contains(base))
            {
                self.unsupported += 1;
                continue;
            }
            let locations = hits(&self.search, target.len(), pattern);
            let [(start, flipped)] = locations.as_slice() else {
                if !locations.is_empty() {
                    self.ambiguous += 1;
                }
                continue;
            };
            let (start, end, reverse) = (*start, *start + pattern.len(), reverse ^ *flipped);
            if end > target.len() {
                self.unsupported += 1;
                continue;
            }
            let kind = feature.kind.to_string();
            let current = target.features().iter().find(|current| {
                current.kind.eq_ignore_ascii_case(&kind)
                    && exact_range(current, target.len()) == Some((start, end, reverse))
            });
            let key = (start, end, reverse, kind.to_ascii_lowercase());
            let label = current.map_or_else(|| label(feature), label);
            let rows = if current.is_some() {
                self.already_annotated += 1;
                &mut self.existing
            } else {
                &mut self.proposals
            };
            let row = rows
                .entry(key.clone())
                .or_insert_with(|| CatalogAnnotationProposal {
                    label: label.clone(),
                    kind,
                    start,
                    end,
                    reverse,
                    sources: vec![],
                    regulatory_class: None,
                    regulatory_class_conflict: false,
                });
            if current.is_none() && row.label != label {
                self.conflicts.insert(key);
            }
            row.record_regulatory_class(current.unwrap_or(feature));
            if !row.sources.contains(identity) {
                row.sources.push(identity.clone());
            }
        }
    }

    fn finish(mut self) -> Self {
        self.ambiguous += self.conflicts.len();
        self.proposals
            .retain(|key, _| !self.conflicts.contains(key));
        self
    }
}

pub(crate) fn review_vendor_annotations(
    target_id: &str,
    target: &DNAsequence,
    snapshot_path: &Path,
) -> Result<VendorAnnotationReview, EngineError> {
    validate_annotation_target(target)?;
    let snapshots = snapshot_path
        .parent()
        .filter(|dir| dir.file_name().is_some_and(|name| name == "snapshots"))
        .ok_or_else(|| {
            invalid(
                "Choose a content-addressed snapshot JSON inside the cache's snapshots directory",
            )
        })?;
    let objects = snapshots
        .parent()
        .ok_or_else(|| invalid("Snapshot has no cache root"))?
        .join("objects");
    for directory in [snapshots, objects.as_path()] {
        if !fs::symlink_metadata(directory).is_ok_and(|meta| meta.is_dir()) {
            return Err(invalid(
                "Cache snapshot and object directories must not be symlinks",
            ));
        }
    }
    let bytes = bounded_file(snapshot_path, MAX_SNAPSHOT_BYTES)?;
    let snapshot_sha256 = sha256_hex_bytes(&bytes);
    if snapshot_path.file_name().and_then(|name| name.to_str())
        != Some(format!("{snapshot_sha256}.json").as_str())
    {
        return Err(invalid(
            "Cache snapshot filename does not match its SHA-256",
        ));
    }
    let mut snapshot: Snapshot = serde_json::from_slice(&bytes)
        .map_err(|error| invalid(format!("Invalid snapshot JSON: {error}")))?;
    if snapshot.schema != "gentle.vendor_plasmid_catalog.v1"
        || snapshot.vendor.trim().is_empty()
        || !public_https(&snapshot.catalog_url)
        || !is_sha256(&snapshot.manifest_sha256)
        || !(1..=MAX_REFERENCES).contains(&snapshot.entries.len())
    {
        return Err(invalid(
            "Expected a valid vendor snapshot selecting 1 to 32 references",
        ));
    }
    snapshot
        .entries
        .sort_by(|a, b| (&a.collection, &a.id).cmp(&(&b.collection, &b.id)));
    if snapshot
        .entries
        .windows(2)
        .any(|pair| (&pair[0].collection, &pair[0].id) == (&pair[1].collection, &pair[1].id))
    {
        return Err(invalid("Duplicate collection/id in vendor snapshot"));
    }
    let mut report = VendorAnnotationReview {
        schema: "gentle.vendor_annotation_review.v1".into(),
        target_id: target_id.into(),
        vendor: snapshot.vendor,
        snapshot_sha256,
        proposals: vec![],
        ambiguous: 0,
        unsupported: 0,
        already_annotated: 0,
        existing_matches: vec![],
        added_proposal_indices: vec![],
        review_sha256: String::new(),
        target_sha256: sha256_hex_bytes(target.forward_bytes()),
        annotation_sha256: annotation_state_fingerprint_sha256(
            target_id,
            target.len(),
            target.is_circular(),
            target.features(),
        )?,
    };
    let mut matches = AnnotationMatches::new(target);
    let mut total_bytes = 0u64;
    let mut total_features = 0usize;
    for entry in snapshot.entries {
        let suffix = object_suffix(&entry)?;
        if !public_https(&entry.page)
            || !public_https(&entry.url)
            || [&entry.collection, &entry.id, &entry.name]
                .into_iter()
                .any(|label| label.trim().is_empty() || label.chars().any(char::is_control))
        {
            return Err(invalid(
                "Invalid source identity or provenance URL in vendor snapshot",
            ));
        }
        total_bytes += entry.bytes;
        if total_bytes > MAX_TOTAL_BYTES {
            return Err(invalid("Catalog review exceeds the 16 MiB object budget"));
        }
        let path = objects.join(format!("{}.{suffix}", entry.sha256));
        let bytes = bounded_file(&path, entry.bytes)?;
        if bytes.len() as u64 != entry.bytes || sha256_hex_bytes(&bytes) != entry.sha256 {
            return Err(invalid(format!(
                "Cached object failed its byte/hash binding: {}",
                entry.id
            )));
        }
        if ["gb", "gbk", "gbff", "genbank"].contains(&suffix) {
            validate_genbank_lengths(&bytes)?;
        }
        let source = crate::dna_sequence::preview::decode_annotated_record(&bytes, &path).map_err(
            |error| {
                invalid(format!(
                    "Cannot decode catalog entry '{}': {error}",
                    entry.id
                ))
            },
        )?;
        total_features += source.features().len();
        if source.is_protein_sequence() || source.len() > MAX_BASES || total_features > MAX_FEATURES
        {
            return Err(invalid("Catalog review exceeds sequence or feature limits"));
        }
        let source_record = VendorAnnotationSource {
            collection: entry.collection,
            id: entry.id,
            name: entry.name,
            page: entry.page,
            sha256: entry.sha256,
        };
        matches.scan(target, &source, &source_record);
    }
    let matches = matches.finish();
    report.ambiguous = matches.ambiguous;
    report.unsupported = matches.unsupported;
    report.already_annotated = matches.already_annotated;
    report.proposals = matches.proposals.into_values().collect();
    report.existing_matches = matches.existing.into_values().collect();
    let binding = serde_json::to_vec(&report).map_err(|error| {
        EngineError::internal(format!("Cannot bind vendor annotation review: {error}"))
    })?;
    report.review_sha256 = sha256_prefixed_bytes(&binding);
    Ok(report)
}

fn load_local_annotation_reference(
    path: &Path,
    expected_sha256: Option<&str>,
) -> Result<SequenceFilePreview, EngineError> {
    let extension = path
        .extension()
        .and_then(|value| value.to_str())
        .map(str::to_ascii_lowercase);
    let genbank = matches!(
        extension.as_deref(),
        Some("gb" | "gbk" | "gbff" | "genbank")
    );
    if !genbank && !matches!(extension.as_deref(), Some("embl" | "emb")) {
        return Err(invalid("Choose an annotated GenBank or EMBL reference"));
    }
    let bytes = bounded_file(path, MAX_OBJECT_BYTES)?;
    if genbank {
        validate_genbank_lengths(&bytes)?;
    }
    let preview = SequenceFilePreview::decode_local_annotation_reference(
        &bytes,
        path.to_path_buf(),
        expected_sha256,
    )
    .map_err(|error| invalid(format!("Cannot decode local reference: {error:#}")))?;
    if preview
        .records
        .iter()
        .any(|source| source.len() > MAX_BASES || source.features().len() > MAX_FEATURES)
    {
        return Err(invalid(
            "Local reference records are limited to 200,000 bases and 512 features each",
        ));
    }
    Ok(preview)
}

#[cfg(any(feature = "desktop-gui", test))]
pub(crate) fn inspect_local_annotation_reference(
    path: &Path,
) -> Result<SequenceFileRecordsPreview, EngineError> {
    Ok(load_local_annotation_reference(path, None)?.summary())
}

pub(crate) fn review_local_annotations(
    target_id: &str,
    target: &DNAsequence,
    request: &LocalAnnotationReferenceRequest,
) -> Result<LocalAnnotationReview, EngineError> {
    validate_annotation_target(target)?;
    let path = Path::new(&request.path);
    let preview = load_local_annotation_reference(path, Some(&request.expected_sha256))?;
    let selected = match request.record_number {
        Some(number) => number
            .checked_sub(1)
            .filter(|index| *index < preview.records.len())
            .ok_or_else(|| {
                invalid(format!(
                    "Local reference record number {number} is out of range; expected 1..={}",
                    preview.records.len()
                ))
            })?,
        None if preview.records.len() == 1 => 0,
        None => {
            return Err(invalid(format!(
                "Local reference contains {} records; explicitly select a one-based record_number",
                preview.records.len(),
            )));
        }
    };
    let reference = LocalAnnotationSource {
        file_name: path
            .file_name()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned(),
        source_sha256: preview.source_sha256.clone(),
        format: preview.format,
        record: preview.summary().records.swap_remove(selected),
    };
    let mut matches = AnnotationMatches::new(target);
    matches.scan(target, &preview.records[selected], &reference);
    let matches = matches.finish();
    let mut review = LocalAnnotationReview {
        schema: "gentle.local_annotation_review.v1".into(),
        target_id: target_id.into(),
        reference,
        proposals: matches.proposals.into_values().collect(),
        existing_matches: matches.existing.into_values().collect(),
        already_annotated: matches.already_annotated,
        ambiguous: matches.ambiguous,
        unsupported: matches.unsupported,
        added_proposal_indices: vec![],
        review_sha256: String::new(),
        target_sha256: sha256_hex_bytes(target.forward_bytes()),
        annotation_sha256: annotation_state_fingerprint_sha256(
            target_id,
            target.len(),
            target.is_circular(),
            target.features(),
        )?,
    };
    // Include the selected source record and ordered proposals, not just file bytes.
    let binding = serde_json::to_vec(&review).map_err(|error| {
        EngineError::internal(format!("Cannot bind local annotation review: {error}"))
    })?;
    review.review_sha256 = sha256_prefixed_bytes(&binding);
    Ok(review)
}

fn checked_selection(mut selected: Vec<usize>) -> Result<Vec<usize>, EngineError> {
    if selected.is_empty() || selected.len() > MAX_FEATURES {
        return Err(invalid("Select between one and 512 reviewed annotations"));
    }
    selected.sort_unstable();
    if selected.windows(2).any(|pair| pair[0] == pair[1]) {
        return Err(invalid("Duplicate catalog annotation selection"));
    }
    Ok(selected)
}

fn build_selected_features<S>(
    proposals: &[CatalogAnnotationProposal<S>],
    selected: &[usize],
    build: impl Fn(&CatalogAnnotationProposal<S>) -> Result<Feature, EngineError>,
) -> Result<Vec<Feature>, EngineError> {
    selected
        .iter()
        .map(|&index| {
            let proposal = proposals.get(index).ok_or_else(|| {
                invalid(format!("Catalog proposal index {index} is out of range"))
            })?;
            build(proposal)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::{Engine, Operation, ProjectState};
    use crate::engine_shell::{ShellCommand, execute_shell_command};
    use gb_io::seq::Seq;

    const PATTERN: &str = "ATCGAAGTTCGTAC";
    const SECOND: &str = "ATGTCCGCTATGCG";
    const THIRD: &str = "CGGAAACTTCTACG";

    fn synthetic_catalog(base: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
        // Three invented local features and no borrowed vendor sequence.
        let mut seq = Seq::empty();
        seq.name = Some("SYNTHETIC".into());
        for (index, bases) in [PATTERN, SECOND, THIRD].iter().enumerate() {
            let start = seq.seq.len() as i64;
            seq.seq.extend_from_slice(bases.as_bytes());
            let mut qualifiers = vec![("label".into(), Some(format!("Toy marker {}", index + 1)))];
            if index == 0 {
                qualifiers.push(("regulatory_class".into(), Some("Enhancer".into())));
            }
            seq.features.push(Feature {
                kind: "misc_feature".into(),
                location: Location::simple_range(start, seq.seq.len() as i64),
                qualifiers,
            });
        }
        let gb = crate::annotated_sequence_io::genbank_bytes(&seq).unwrap();
        fs::create_dir(base.join("snapshots")).unwrap();
        fs::create_dir(base.join("objects")).unwrap();
        let digest = sha256_hex_bytes(&gb);
        let object = format!("objects/{digest}.gb");
        let path = base.join(&object);
        fs::write(&path, &gb).unwrap();
        let json = serde_json::to_vec(&serde_json::json!({
            "schema": "gentle.vendor_plasmid_catalog.v1",
            "vendor": "Synthetic",
            "catalog_url": "https://example.org/catalog",
            "manifest_sha256": sha256_hex_bytes(b"synthetic manifest"),
            "entries": [{"collection":"test", "id":"one", "name":"Toy reference", "page":"https://example.org/one", "url":"https://example.org/one.gb", "bytes":gb.len(), "sha256":digest, "object":object}]
        })).unwrap();
        let snapshot = base
            .join("snapshots")
            .join(format!("{}.json", sha256_hex_bytes(&json)));
        fs::write(&snapshot, json).unwrap();
        (snapshot, path)
    }

    #[test]
    fn vendor_annotation_review_shared_operation_is_read_only() {
        let dir = tempfile::tempdir().unwrap();
        let (snapshot, _) = synthetic_catalog(dir.path());
        let mut state = super::super::ProjectState::default();
        state.sequences.insert(
            "target".into(),
            DNAsequence::from_sequence(PATTERN).unwrap(),
        );
        let op = Operation::SuggestVendorPlasmidAnnotations {
            seq_id: "target".into(),
            snapshot_path: snapshot.to_str().unwrap().into(),
        };
        let lifecycle = super::super::LifecycleRequest::Operation(&op);
        assert!(lifecycle.preserves_project_content());
        let mut engine = GentleEngine::from_state_for(state, lifecycle);
        let before = serde_json::to_value(engine.state()).unwrap();
        let command = ShellCommand::Op {
            payload: serde_json::to_string(&op).unwrap(),
        };
        assert!(
            command.is_state_mutating(),
            "generic op approval must precede the file read"
        );
        let out = execute_shell_command(&mut engine, &command).unwrap();
        assert!(!out.state_changed);
        let review: VendorAnnotationReview =
            serde_json::from_value(out.output["result"]["vendor_annotation_review"].clone())
                .unwrap();
        assert_eq!(review.schema, "gentle.vendor_annotation_review.v1");
        assert_eq!(review.proposals.len(), 1);
        assert_eq!(
            (review.proposals[0].start, review.proposals[0].end),
            (0, PATTERN.len())
        );
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.undo_available(), 0);
    }

    #[test]
    fn vendor_annotation_review_applies_one_bound_reverse_hit() {
        let dir = tempfile::tempdir().unwrap();
        let (snapshot, _) = synthetic_catalog(dir.path());
        let mut bytes = b"CCCC".to_vec();
        bytes.extend(bio::alphabets::dna::revcomp(PATTERN.as_bytes()));
        let dna = DNAsequence::from_sequence(std::str::from_utf8(&bytes).unwrap()).unwrap();
        let mut state = super::super::ProjectState::default();
        state.sequences.insert("target".into(), dna);
        let mut engine = GentleEngine::from_state(state);
        let target = &engine.state().sequences["target"];
        let report = review_vendor_annotations("target", target, &snapshot).unwrap();
        assert!(target.features().is_empty());
        assert_eq!(report.proposals.len(), 1);
        let row = &report.proposals[0];
        assert_eq!(
            (row.start, row.end, row.reverse),
            (4, 4 + PATTERN.len(), true)
        );
        assert_eq!(row.sources[0].id, "one");
        assert_eq!(row.regulatory_class.as_deref(), Some("enhancer"));
        let reviewed_feature = report.build_proposal(row).unwrap();
        #[cfg(feature = "desktop-gui")]
        assert_eq!(
            crate::render_dna::RenderDna::feature_color(&reviewed_feature),
            eframe::egui::Color32::from_rgb(45, 150, 65)
        );

        let request = report.batch_request(snapshot.to_str().unwrap().into(), vec![0]);
        for expected_review_sha256 in [None, Some(sha256_prefixed_bytes(b"other review"))] {
            let error = engine
                .apply(Operation::ApplyVendorPlasmidAnnotations {
                    request: VendorAnnotationBatchRequest {
                        expected_review_sha256,
                        ..request.clone()
                    },
                })
                .unwrap_err();
            assert!(error.message.contains("scan again"));
            assert!(engine.state().sequences["target"].features().is_empty());
        }
        let op = Operation::ApplyVendorPlasmidAnnotations { request };
        let command = ShellCommand::Op {
            payload: serde_json::to_string(&op).unwrap(),
        };
        assert!(command.is_state_mutating());
        let result = execute_shell_command(&mut engine, &command).unwrap();
        assert!(result.state_changed);
        assert_eq!(
            result.output["result"]["changed_seq_ids"],
            serde_json::json!(["target"])
        );
        let target = &engine.state().sequences["target"];
        assert_eq!(target.forward_bytes(), bytes);
        assert_eq!(target.features().len(), 1);
        let feature = &target.features()[0];
        assert_eq!(
            feature.qualifier_values("regulatory_class").next(),
            Some("enhancer")
        );
        assert_eq!(
            serde_json::to_value(feature).unwrap(),
            serde_json::to_value(reviewed_feature).unwrap()
        );
        assert_eq!(
            exact_range(feature, target.len()),
            Some((4, 4 + PATTERN.len(), true))
        );
        assert!(
            feature
                .qualifier_values("note")
                .any(|note| note.contains(&report.snapshot_sha256))
        );
        assert!(engine.apply(op).is_err());
        engine.undo_last_operation().unwrap();
        assert!(engine.state().sequences["target"].features().is_empty());
    }

    #[test]
    fn vendor_annotation_regulatory_class_conflict_never_picks_a_source_by_order() {
        let target = DNAsequence::from_sequence(PATTERN).unwrap();
        for classes in [["enhancer", "silencer"], ["silencer", "enhancer"]] {
            let mut matches = AnnotationMatches::new(&target);
            for class in classes {
                let mut source = DNAsequence::from_sequence(PATTERN).unwrap();
                source.features_mut().push(Feature {
                    kind: "regulatory".into(),
                    location: Location::simple_range(0, PATTERN.len() as i64),
                    qualifiers: vec![
                        ("label".into(), Some("Same label".into())),
                        ("regulatory_class".into(), Some(class.into())),
                    ],
                });
                matches.scan(&target, &source, &class);
            }
            let matches = matches.finish();
            assert_eq!(matches.proposals.len(), 1);
            let proposal = matches.proposals.values().next().unwrap();
            assert!(proposal.regulatory_class_conflict);
            assert!(proposal.regulatory_class.is_none());
            assert_eq!(proposal.sources.len(), 2);
            let addition = proposal.build_addition([]).unwrap();
            assert_eq!(addition.qualifier_values("regulatory_class").count(), 0);
        }
    }

    #[test]
    fn vendor_annotation_batch_preserves_existing_features_and_uses_one_undo_step() {
        let dir = tempfile::tempdir().unwrap();
        let (snapshot, object) = synthetic_catalog(dir.path());
        let mut dna = DNAsequence::from_sequence(&format!("{PATTERN}{SECOND}{THIRD}")).unwrap();
        let existing = Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(0, PATTERN.len() as i64),
            qualifiers: vec![
                ("label".into(), Some("Existing project label".into())),
                ("regulatory_class".into(), Some("silencer".into())),
            ],
        };
        dna.features_mut().push(existing.clone());
        let mut state = ProjectState::default();
        state.sequences.insert("target".into(), dna);
        let mut engine = GentleEngine::from_state(state);
        let review =
            review_vendor_annotations("target", &engine.state().sequences["target"], &snapshot)
                .unwrap();
        assert_eq!(review.proposals.len(), 2);
        assert_eq!(review.already_annotated, 1);
        assert_eq!(review.existing_matches[0].label, "Existing project label");
        assert_eq!(
            review.existing_matches[0].regulatory_class.as_deref(),
            Some("silencer")
        );
        let before = serde_json::to_value(engine.state()).unwrap();
        let operation = |indices| Operation::ApplyVendorPlasmidAnnotations {
            request: review.batch_request(snapshot.to_str().unwrap().into(), indices),
        };
        let undo_before = engine.undo_available();
        for invalid in [vec![], vec![0, 0], vec![0, 2]] {
            assert!(engine.apply(operation(invalid)).is_err());
            assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
            assert_eq!(engine.undo_available(), undo_before);
        }
        let mut bytes = fs::read(&object).unwrap();
        bytes[0] ^= 1;
        fs::write(&object, &bytes).unwrap();
        assert!(engine.apply(operation(vec![0, 1])).is_err());
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        bytes[0] ^= 1;
        fs::write(&object, bytes).unwrap();

        let mut legacy_request =
            review.batch_request(snapshot.to_str().unwrap().into(), vec![1, 0]);
        legacy_request.expected_review_sha256 = None;
        let mut detached = engine.fork_detached_execution();
        let outcome = detached
            .engine_mut()
            .apply(Operation::ApplyVendorPlasmidAnnotations {
                request: legacy_request,
            })
            .unwrap();
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        engine.commit_detached_execution(&mut detached).unwrap();
        let receipt = outcome.vendor_annotation_review.unwrap();
        assert_eq!(receipt.added_proposal_indices, [0, 1]);
        assert_eq!(receipt.existing_matches.len(), 1);
        assert_eq!(engine.undo_available(), undo_before + 1);
        let target = &engine.state().sequences["target"];
        assert_eq!(target.features().len(), 3);
        assert_eq!(
            serde_json::to_value(&target.features()[0]).unwrap(),
            serde_json::to_value(existing).unwrap()
        );
        assert!(engine.apply(operation(vec![0, 1])).is_err());
        engine.undo_last_operation().unwrap();
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        engine.redo_last_operation().unwrap();
        assert_eq!(engine.state().sequences["target"].features().len(), 3);
    }

    fn synthetic_local_record(label: &str, format: SequenceFileFormat) -> Vec<u8> {
        // Same invented record identity and bases; only the annotation differs.
        let mut seq = Seq::empty();
        seq.name = Some("DUPLICATE".into());
        seq.accession = Some("SYNTHETIC".into());
        seq.seq = PATTERN.as_bytes().to_vec();
        seq.features.push(Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(0, PATTERN.len() as i64),
            qualifiers: vec![
                ("label".into(), Some(label.to_owned())),
                ("regulatory_class".into(), Some("silencer".into())),
            ],
        });
        match format {
            SequenceFileFormat::GenBank => {
                crate::annotated_sequence_io::genbank_bytes(&seq).unwrap()
            }
            SequenceFileFormat::Embl => crate::annotated_sequence_io::embl_bytes(&seq).unwrap(),
            _ => panic!("test supports GenBank and EMBL"),
        }
    }

    #[test]
    fn local_annotation_reference_requires_an_explicit_record_and_binds_the_adoption() {
        let dir = tempfile::tempdir().unwrap();
        for (extension, format) in [
            ("gb", SequenceFileFormat::GenBank),
            ("embl", SequenceFileFormat::Embl),
        ] {
            for crlf in [false, true] {
                let path = dir
                    .path()
                    .join(format!("same name's reference.{extension}"));
                let first = synthetic_local_record("First marker", format);
                let second = synthetic_local_record("Second marker", format);
                let document = format!(
                    "{}\n{}",
                    String::from_utf8(first).unwrap(),
                    String::from_utf8(second).unwrap()
                );
                let document = if crlf {
                    document.replace('\n', "\r\n")
                } else {
                    document
                };
                fs::write(&path, document.as_bytes()).unwrap();

                let inventory = inspect_local_annotation_reference(&path).unwrap();
                assert_eq!(inventory.records.len(), 2);
                assert_eq!(inventory.records[0].name, inventory.records[1].name);
                assert_eq!(
                    inventory.records[0].accession,
                    inventory.records[1].accession
                );
                let reference = |record_number| LocalAnnotationReferenceRequest {
                    path: path.to_str().unwrap().into(),
                    expected_sha256: inventory.source_sha256.clone(),
                    record_number,
                };
                let mut state = ProjectState::default();
                state.sequences.insert(
                    "target".into(),
                    DNAsequence::from_sequence(PATTERN).unwrap(),
                );
                let mut engine = GentleEngine::from_state(state);
                let before = serde_json::to_value(engine.state()).unwrap();
                for (selection, message) in [
                    (None, "explicitly select"),
                    (Some(0), "out of range"),
                    (Some(3), "out of range"),
                ] {
                    let error = engine
                        .apply(Operation::ReviewLocalAnnotationReference {
                            seq_id: "target".into(),
                            reference: reference(selection),
                        })
                        .unwrap_err();
                    assert!(error.message.contains(message), "{}", error.message);
                }
                let command = ShellCommand::Op {
                    payload: serde_json::to_string(&Operation::ReviewLocalAnnotationReference {
                        seq_id: "target".into(),
                        reference: reference(Some(2)),
                    })
                    .unwrap(),
                };
                assert!(
                    command.is_state_mutating(),
                    "generic op confirmation precedes the local file read"
                );
                let out = execute_shell_command(&mut engine, &command).unwrap();
                assert!(!out.state_changed);
                assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
                let review: LocalAnnotationReview =
                    serde_json::from_value(out.output["result"]["local_annotation_review"].clone())
                        .unwrap();
                assert_eq!(review.reference.record.record_number, 2);
                assert_eq!(review.reference.format, format);
                assert_eq!(review.reference.source_sha256, inventory.source_sha256);
                assert_eq!(review.proposals.len(), 1);
                assert_eq!(review.proposals[0].label, "Second marker");
                assert_eq!(
                    review.proposals[0].regulatory_class.as_deref(),
                    Some("silencer")
                );

                let apply = review.batch_request(path.to_str().unwrap().into(), vec![0]);
                let mut wrong_record = apply.clone();
                wrong_record.reference.record_number = Some(1);
                assert!(
                    engine
                        .apply(Operation::ApplyLocalReferenceAnnotations {
                            request: wrong_record
                        })
                        .unwrap_err()
                        .message
                        .contains("proposals changed")
                );
                fs::write(&path, format!("{document}\n")).unwrap();
                assert!(
                    engine
                        .apply(Operation::ApplyLocalReferenceAnnotations {
                            request: apply.clone()
                        })
                        .unwrap_err()
                        .message
                        .contains("changed since preview")
                );
                assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);

                fs::write(&path, document.as_bytes()).unwrap();
                let out = engine
                    .apply(Operation::ApplyLocalReferenceAnnotations { request: apply })
                    .unwrap();
                assert_eq!(
                    out.local_annotation_review.unwrap().added_proposal_indices,
                    [0]
                );
                let feature = &engine.state().sequences["target"].features()[0];
                assert_eq!(label(feature), "Second marker");
                assert_eq!(
                    feature.qualifier_values("regulatory_class").next(),
                    Some("silencer")
                );
                assert!(
                    feature
                        .qualifier_values("note")
                        .any(|note| note.contains(&inventory.source_sha256))
                );
                assert_eq!(fs::read(&path).unwrap(), document.as_bytes());
                assert_eq!(engine.undo_available(), 1);
                engine.undo_last_operation().unwrap();
                assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
            }
        }
    }

    #[test]
    fn local_annotation_reference_single_record_can_be_unambiguous() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("one.embl");
        fs::write(
            &path,
            synthetic_local_record("Only marker", SequenceFileFormat::Embl),
        )
        .unwrap();
        let preview = inspect_local_annotation_reference(&path).unwrap();
        let review = review_local_annotations(
            "target",
            &DNAsequence::from_sequence(PATTERN).unwrap(),
            &LocalAnnotationReferenceRequest {
                path: path.to_str().unwrap().into(),
                expected_sha256: preview.source_sha256,
                record_number: None,
            },
        )
        .unwrap();
        assert_eq!(review.reference.record.record_number, 1);
        assert_eq!(review.proposals[0].label, "Only marker");
    }

    #[test]
    fn vendor_annotation_review_withholds_repeats_and_rejects_tampered_cache() {
        let dir = tempfile::tempdir().unwrap();
        let (snapshot, object) = synthetic_catalog(dir.path());
        let dna = DNAsequence::from_sequence(&PATTERN.repeat(2)).unwrap();
        let report = review_vendor_annotations("target", &dna, &snapshot).unwrap();
        assert!(report.proposals.is_empty());
        assert_eq!(report.ambiguous, 1);
        let mut bytes = fs::read(&object).unwrap();
        let last = bytes.last_mut().unwrap();
        *last ^= 1;
        fs::write(object, bytes).unwrap();
        let error = review_vendor_annotations("target", &dna, &snapshot).unwrap_err();
        assert!(error.message.contains("byte/hash binding"));
    }
}

impl GentleEngine {
    fn checked_catalog_target(
        &self,
        seq_id: &str,
        expected_target_sha256: &str,
        expected_annotation_sha256: &str,
    ) -> Result<&DNAsequence, EngineError> {
        let target = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| invalid("Reviewed sequence no longer exists"))?;
        if sha256_hex_bytes(target.forward_bytes()) != expected_target_sha256
            || annotation_state_fingerprint_sha256(
                seq_id,
                target.len(),
                target.is_circular(),
                target.features(),
            )? != expected_annotation_sha256
        {
            return Err(invalid(
                "Sequence or annotations changed; scan the reference again",
            ));
        }
        Ok(target)
    }

    fn append_catalog_annotations(
        &mut self,
        seq_id: &str,
        additions: Vec<Feature>,
    ) -> Result<(), EngineError> {
        // All selections, coordinates and source checks have passed before writing.
        let target = self
            .state
            .sequences
            .get_mut(seq_id)
            .ok_or_else(|| invalid("Reviewed sequence no longer exists"))?;
        target.features_mut().extend(additions);
        Ok(())
    }

    pub(super) fn apply_vendor_annotation_batch(
        &mut self,
        request: VendorAnnotationBatchRequest,
    ) -> Result<VendorAnnotationReview, EngineError> {
        let selected = checked_selection(request.selected_indices)?;
        let target = self.checked_catalog_target(
            &request.seq_id,
            &request.expected_target_sha256,
            &request.expected_annotation_sha256,
        )?;
        let mut review =
            review_vendor_annotations(&request.seq_id, target, Path::new(&request.snapshot_path))?;
        if review.snapshot_sha256 != request.expected_snapshot_sha256 {
            return Err(invalid("Catalog snapshot changed; scan the catalog again"));
        }
        let needs_class_review = selected.iter().any(|&index| {
            review
                .proposals
                .get(index)
                .is_some_and(|row| row.regulatory_class.is_some() || row.regulatory_class_conflict)
        });
        if match &request.expected_review_sha256 {
            Some(expected) => expected != &review.review_sha256,
            None => needs_class_review,
        } {
            return Err(invalid(
                "Catalog annotation review changed or is missing; scan again",
            ));
        }
        let additions = build_selected_features(&review.proposals, &selected, |proposal| {
            review.build_proposal(proposal)
        })?;
        self.append_catalog_annotations(&request.seq_id, additions)?;
        review.added_proposal_indices = selected;
        Ok(review)
    }

    pub(super) fn apply_local_annotation_batch(
        &mut self,
        request: LocalAnnotationBatchRequest,
    ) -> Result<LocalAnnotationReview, EngineError> {
        let selected = checked_selection(request.selected_indices)?;
        let target = self.checked_catalog_target(
            &request.seq_id,
            &request.expected_target_sha256,
            &request.expected_annotation_sha256,
        )?;
        let mut review = review_local_annotations(&request.seq_id, target, &request.reference)?;
        if review.review_sha256 != request.expected_review_sha256 {
            return Err(invalid(
                "Local reference record or proposals changed; scan the selected record again",
            ));
        }
        let additions = build_selected_features(&review.proposals, &selected, |proposal| {
            review.build_proposal(proposal)
        })?;
        self.append_catalog_annotations(&request.seq_id, additions)?;
        review.added_proposal_indices = selected;
        Ok(review)
    }
}
