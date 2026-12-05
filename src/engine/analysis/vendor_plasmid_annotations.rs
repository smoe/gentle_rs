//! Read-only feature proposals from an explicitly selected vendor cache snapshot.

use super::{DNAsequence, EngineError, ErrorCode};
#[cfg(any(feature = "desktop-gui", test))]
use super::{
    Engine, FeatureLocationEditStrand, FeatureRecordCreateRequest, FeatureRecordCurationRequest,
    FeatureRecordQualifier, GentleEngine, OpResult, Operation,
};
use crate::{
    digest_utils::sha256_hex_bytes, feature_record_curation::annotation_state_fingerprint_sha256,
};
use gb_io::seq::{Feature, Location};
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

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct VendorAnnotationSource {
    pub collection: String,
    pub id: String,
    pub name: String,
    pub page: String,
    pub sha256: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct VendorAnnotationProposal {
    pub label: String,
    pub kind: String,
    pub start: usize,
    pub end: usize,
    pub reverse: bool,
    pub sources: Vec<VendorAnnotationSource>,
}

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
    target_sha256: String,
    annotation_sha256: String,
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

pub(crate) fn review_vendor_annotations(
    target_id: &str,
    target: &DNAsequence,
    snapshot_path: &Path,
) -> Result<VendorAnnotationReview, EngineError> {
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
        target_sha256: sha256_hex_bytes(target.forward_bytes()),
        annotation_sha256: annotation_state_fingerprint_sha256(
            target_id,
            target.len(),
            target.is_circular(),
            target.features(),
        )?,
    };
    let mut search = target.forward_bytes().to_ascii_uppercase();
    if target.is_circular() {
        search.extend_from_within(..);
    }
    let mut proposals = BTreeMap::<(usize, usize, bool, String), VendorAnnotationProposal>::new();
    let mut conflicts = BTreeSet::new();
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
        // Avoid allocating an unchecked LOCUS length in the GenBank reader.
        if ["gb", "gbk", "gbff", "genbank"].contains(&suffix) {
            let header = bytes
                .split(|byte| *byte == b'\n')
                .next()
                .unwrap_or_default();
            let header =
                std::str::from_utf8(header).map_err(|_| invalid("GenBank LOCUS is not UTF-8"))?;
            let fields: Vec<_> = header.split_whitespace().collect();
            if !fields.windows(2).any(|pair| {
                pair[1].eq_ignore_ascii_case("bp")
                    && pair[0]
                        .parse::<usize>()
                        .is_ok_and(|len| (1..=MAX_BASES).contains(&len))
            }) {
                return Err(invalid("Cached GenBank input needs a bounded LOCUS length"));
            }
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
        let bases = source.forward_bytes().to_ascii_uppercase();
        for feature in source.features() {
            if feature.kind.eq_ignore_ascii_case("source")
                || feature.kind.eq_ignore_ascii_case("primer_bind")
            {
                continue;
            }
            let Some((lo, hi, reverse)) = exact_range(feature, bases.len()) else {
                report.unsupported += 1;
                continue;
            };
            let pattern = &bases[lo..hi];
            if pattern.len() < MIN_FEATURE_BP || !pattern.iter().all(|base| b"ACGT".contains(base))
            {
                report.unsupported += 1;
                continue;
            }
            let locations = hits(&search, target.len(), pattern);
            let [(start, flipped)] = locations.as_slice() else {
                if !locations.is_empty() {
                    report.ambiguous += 1;
                }
                continue;
            };
            let (start, end, reverse) = (*start, *start + pattern.len(), reverse ^ *flipped);
            if end > target.len() {
                report.unsupported += 1;
                continue;
            }
            let kind = feature.kind.to_string();
            if target.features().iter().any(|current| {
                current.kind.eq_ignore_ascii_case(&kind)
                    && exact_range(current, target.len()) == Some((start, end, reverse))
            }) {
                report.already_annotated += 1;
                continue;
            }
            let key = (start, end, reverse, kind.to_ascii_lowercase());
            let label = label(feature);
            let row = proposals
                .entry(key.clone())
                .or_insert_with(|| VendorAnnotationProposal {
                    label: label.clone(),
                    kind,
                    start,
                    end,
                    reverse,
                    sources: vec![],
                });
            if row.label != label {
                conflicts.insert(key);
            }
            if !row
                .sources
                .iter()
                .any(|old| old.id == source_record.id && old.collection == source_record.collection)
            {
                row.sources.push(source_record.clone());
            }
        }
    }
    report.ambiguous += conflicts.len();
    report.proposals = proposals
        .into_iter()
        .filter_map(|(key, row)| (!conflicts.contains(&key)).then_some(row))
        .collect();
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine_shell::{ShellCommand, execute_shell_command};
    use gb_io::seq::Seq;

    const PATTERN: &str = "ATCGAAGTTCGTAC";

    fn synthetic_catalog(base: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
        // One invented local feature and no borrowed vendor sequence.
        let mut seq = Seq::empty();
        seq.name = Some("SYNTHETIC".into());
        seq.seq = PATTERN.as_bytes().to_vec();
        seq.features.push(Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(0, PATTERN.len() as i64),
            qualifiers: vec![("label".into(), Some("Toy marker".into()))],
        });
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

        let result = engine.apply_vendor_annotation(&report, 0).unwrap();
        assert_eq!(result.changed_seq_ids, ["target"]);
        let target = &engine.state().sequences["target"];
        assert_eq!(target.forward_bytes(), bytes);
        assert_eq!(target.features().len(), 1);
        let feature = &target.features()[0];
        assert_eq!(
            exact_range(feature, target.len()),
            Some((4, 4 + PATTERN.len(), true))
        );
        assert!(
            feature
                .qualifier_values("note")
                .any(|note| note.contains(&report.snapshot_sha256))
        );
        assert!(engine.apply_vendor_annotation(&report, 0).is_err());
        engine.undo_last_operation().unwrap();
        assert!(engine.state().sequences["target"].features().is_empty());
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

#[cfg(any(feature = "desktop-gui", test))]
impl GentleEngine {
    pub(crate) fn apply_vendor_annotation(
        &mut self,
        review: &VendorAnnotationReview,
        row: usize,
    ) -> Result<OpResult, EngineError> {
        let target = self
            .state
            .sequences
            .get(&review.target_id)
            .ok_or_else(|| invalid("Reviewed sequence no longer exists"))?;
        if sha256_hex_bytes(target.forward_bytes()) != review.target_sha256
            || annotation_state_fingerprint_sha256(
                &review.target_id,
                target.len(),
                target.is_circular(),
                target.features(),
            )? != review.annotation_sha256
        {
            return Err(invalid(
                "Sequence or annotations changed; scan the catalog again",
            ));
        }
        let proposal = review
            .proposals
            .get(row)
            .ok_or_else(|| invalid("Select one reviewed annotation"))?;
        let mut qualifiers = vec![FeatureRecordQualifier {
            key: "label".into(),
            value: Some(proposal.label.clone()),
        }];
        for source in &proposal.sources {
            qualifiers.push(FeatureRecordQualifier {
                key: "note".into(),
                value: Some(format!("Exact match to {} annotation {}/{}; source SHA-256 {}; catalog snapshot SHA-256 {}", review.vendor, source.collection, source.id, source.sha256, review.snapshot_sha256)),
            });
        }
        self.apply(Operation::ApplyFeatureRecordCuration {
            request: FeatureRecordCurationRequest::Create(FeatureRecordCreateRequest {
                seq_id: review.target_id.clone(),
                feature_kind: proposal.kind.clone(),
                start_0based: proposal.start as i64,
                end_0based_exclusive: proposal.end as i64,
                strand: if proposal.reverse {
                    FeatureLocationEditStrand::Reverse
                } else {
                    FeatureLocationEditStrand::Forward
                },
                qualifiers,
                expected_annotation_state_fingerprint_sha256: Some(
                    review.annotation_sha256.clone(),
                ),
            }),
        })
    }
}
