//! Bounded exact-match preview of existing oligos; no annotations or stock records.

use super::{EngineError, ErrorCode, GentleEngine};
use crate::digest_utils::{canonical_oligo_sequence, oligo_full_id, sha256_hex_bytes};
use gentle_protocol::primer_library::{
    MAX_PRIMER_LIBRARY_TARGETS, PRIMER_LIBRARY_PREVIEW_SCHEMA, PrimerLibraryMatchStatus,
    PrimerLibraryPlacement, PrimerLibraryPreview, PrimerLibraryPreviewRequest,
    PrimerLibraryPrimerPreview, PrimerLibraryTarget, PrimerLibraryTargetMatch,
};
use memchr::memmem::Finder;
use std::{
    collections::BTreeSet,
    fs::{self, OpenOptions},
    io::Read,
    path::Path,
};

const MAX_FILE_BYTES: u64 = 512 * 1024;
const MAX_PRIMERS: usize = 256;
const MAX_OLIGO_BP: usize = 128;
const MAX_TARGET_BASES: usize = 2_000_000;
const MAX_SCAN_BUDGET: usize = 64_000_000;

fn read_table(path: &Path) -> Result<Vec<u8>, EngineError> {
    let io = |error| EngineError::new(ErrorCode::Io, format!("Primer table input: {error}"));
    if !fs::symlink_metadata(path).map_err(io)?.is_file() {
        return Err(EngineError::invalid_input(
            "Primer table must be a regular, non-symlink file",
        ));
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
    if !metadata.is_file() || metadata.len() > MAX_FILE_BYTES {
        return Err(EngineError::invalid_input(
            "Primer table must be a regular file of at most 512 KiB",
        ));
    }
    let mut bytes = Vec::new();
    file.take(MAX_FILE_BYTES + 1)
        .read_to_end(&mut bytes)
        .map_err(io)?;
    if bytes.len() as u64 > MAX_FILE_BYTES {
        return Err(EngineError::invalid_input("Primer table exceeds 512 KiB"));
    }
    Ok(bytes)
}

fn parse_table(
    bytes: &[u8],
    delimiter: u8,
) -> Result<Vec<PrimerLibraryPrimerPreview>, EngineError> {
    let invalid_table =
        |error| EngineError::invalid_input(format!("Invalid primer table: {error}"));
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .trim(csv::Trim::All)
        .from_reader(bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes));
    let mut columns = BTreeSet::new();
    let headers: Vec<_> = reader
        .headers()
        .map_err(invalid_table)?
        .iter()
        .map(str::to_ascii_lowercase)
        .collect();
    if headers
        .iter()
        .any(|name| name.is_empty() || !columns.insert(name))
    {
        return Err(EngineError::invalid_input(
            "Primer table headers must be nonempty and unique",
        ));
    }
    let column = |name| headers.iter().position(|header| header == name);
    let (Some(name), Some(sequence)) = (column("name"), column("sequence")) else {
        return Err(EngineError::invalid_input(
            "Primer table requires Name and Sequence columns",
        ));
    };
    let description = column("description");
    let labels = column("labels");
    let mut primers = Vec::new();
    for (index, record) in reader.records().enumerate() {
        if index == MAX_PRIMERS {
            return Err(EngineError::invalid_input(format!(
                "Primer table exceeds {MAX_PRIMERS} data rows"
            )));
        }
        let record = record.map_err(invalid_table)?;
        let row = index + 1;
        let get_optional = |column: Option<usize>| {
            column
                .and_then(|column| record.get(column))
                .filter(|value| !value.is_empty())
                .map(str::to_owned)
        };
        let name = &record[name];
        if name.is_empty() || name.len() > 256 || name.chars().any(char::is_control) {
            return Err(EngineError::invalid_input(format!(
                "Primer row {row} requires a name of 1-256 UTF-8 bytes without control characters"
            )));
        }
        let sequence_5_to_3 = canonical_oligo_sequence(&record[sequence]);
        if sequence_5_to_3.is_empty()
            || sequence_5_to_3.len() > MAX_OLIGO_BP
            || !sequence_5_to_3
                .bytes()
                .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
        {
            return Err(EngineError::invalid_input(format!(
                "Primer row {row} must contain 1-{MAX_OLIGO_BP} unambiguous DNA bases after normalization"
            )));
        }
        primers.push(PrimerLibraryPrimerPreview {
            row,
            name: name.into(),
            description: get_optional(description),
            labels: get_optional(labels),
            oligo_id: oligo_full_id(&sequence_5_to_3),
            sequence_5_to_3,
            matches: Vec::new(),
        });
    }
    if primers.is_empty() {
        return Err(EngineError::invalid_input("Primer table has no data rows"));
    }
    Ok(primers)
}

fn exact_placements(search: &[u8], length: usize, primer: &[u8]) -> Vec<PrimerLibraryPlacement> {
    if primer.len() > length {
        return vec![];
    }
    let reverse = bio::alphabets::dna::revcomp(primer);
    let mut placements = Vec::new();
    for (pattern, reverse) in [(primer, false), (reverse.as_slice(), true)] {
        let finder = Finder::new(pattern);
        let mut offset = 0;
        while let Some(hit) = finder.find(&search[offset..]) {
            let start = offset + hit;
            if start >= length {
                break;
            }
            placements.push(PrimerLibraryPlacement {
                start_0based: start,
                end_0based_exclusive: start + primer.len(),
                reverse,
            });
            if placements.len() == 2 {
                return placements;
            }
            offset = start + 1;
        }
    }
    placements
}

impl GentleEngine {
    pub(super) fn preview_primer_library(
        &self,
        request: PrimerLibraryPreviewRequest,
    ) -> Result<PrimerLibraryPreview, EngineError> {
        if request.seq_ids.is_empty()
            || request.seq_ids.len() > MAX_PRIMER_LIBRARY_TARGETS
            || request.seq_ids.iter().collect::<BTreeSet<_>>().len() != request.seq_ids.len()
        {
            return Err(EngineError::invalid_input(format!(
                "Select 1-{MAX_PRIMER_LIBRARY_TARGETS} distinct project sequence IDs"
            )));
        }
        let picked = request
            .seq_ids
            .iter()
            .map(|id| {
                let dna = self.state.sequences.get(id).ok_or_else(|| {
                    EngineError::new(
                        ErrorCode::NotFound,
                        format!("Primer preview target '{id}' is not loaded"),
                    )
                })?;
                if dna.is_empty() || dna.is_protein_sequence() {
                    return Err(EngineError::invalid_input(format!(
                        "Primer preview target '{id}' must be a nonempty nucleotide sequence"
                    )));
                }
                Ok(dna)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let total_bases = picked
            .iter()
            .fold(0usize, |total, dna| total.saturating_add(dna.len()));
        if total_bases > MAX_TARGET_BASES {
            return Err(EngineError::invalid_input(
                "Primer preview targets exceed 2 million bases in total",
            ));
        }
        let path = Path::new(&request.path);
        let delimiter = match path.extension().and_then(|ext| ext.to_str()) {
            Some(ext) if ext.eq_ignore_ascii_case("csv") => b',',
            Some(ext) if ext.eq_ignore_ascii_case("tsv") => b'\t',
            _ => {
                return Err(EngineError::invalid_input(
                    "Primer table must have a .csv or .tsv extension",
                ));
            }
        };
        let bytes = read_table(path)?;
        let mut primers = parse_table(&bytes, delimiter)?;
        if total_bases.saturating_mul(primers.len()) > MAX_SCAN_BUDGET {
            return Err(EngineError::invalid_input(
                "Primer preview exceeds the scan budget; select fewer sequences or primers",
            ));
        }
        let max_overlap = primers
            .iter()
            .map(|primer| primer.sequence_5_to_3.len() - 1)
            .max()
            .unwrap_or(0);
        let mut targets = Vec::with_capacity(picked.len());
        for (seq_id, dna) in request.seq_ids.into_iter().zip(picked) {
            let length = dna.len();
            let mut search = dna.forward_bytes().to_ascii_uppercase();
            if dna.is_circular() {
                search.extend_from_within(..max_overlap.min(length - 1));
            }
            for primer in &mut primers {
                let placements =
                    exact_placements(&search, length, primer.sequence_5_to_3.as_bytes());
                let status = match placements.len() {
                    0 => PrimerLibraryMatchStatus::Unmatched,
                    1 => PrimerLibraryMatchStatus::Unique,
                    _ => PrimerLibraryMatchStatus::Ambiguous,
                };
                primer.matches.push(PrimerLibraryTargetMatch {
                    seq_id: seq_id.clone(),
                    status,
                    placements,
                });
            }
            targets.push(PrimerLibraryTarget {
                seq_id,
                length_bp: length,
                circular: dna.is_circular(),
                sequence_sha256: sha256_hex_bytes(dna.forward_bytes()),
            });
        }
        Ok(PrimerLibraryPreview {
            schema: PRIMER_LIBRARY_PREVIEW_SCHEMA.into(),
            source_sha256: sha256_hex_bytes(&bytes),
            targets,
            primers,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        dna_sequence::DNAsequence,
        engine::{Engine, LifecycleRequest, Operation, ProjectState},
        engine_shell::{ShellCommand, execute_shell_command},
    };

    // Invented strings and table rows; no association with a real assay.
    const CSV: &[u8] = b"Name,Sequence,Description,Labels\r\nFirst,acct,\"example, note\",test\r\nAlias,A C C T,,\r\nReverse,TAGG,,\r\nRepeated,ACG,,\r\nWrap,CGACG,,\r\nAbsent,GGGG,,\r\n";

    #[test]
    fn primer_library_preview_reports_exact_per_target_matches_without_project_changes() {
        let root = tempfile::tempdir().unwrap();
        let path = root.path().join("lab's primers.CSV");
        fs::write(&path, CSV).unwrap();
        let mut state = ProjectState::default();
        let mut circular = DNAsequence::from_sequence("ACGACCTAACG").unwrap();
        state.sequences.insert("linear".into(), circular.clone());
        circular.set_circular(true);
        state.sequences.insert("circle".into(), circular);
        let mut engine = GentleEngine::from_state(state);
        let before = serde_json::to_value(engine.state()).unwrap();
        let history = engine.history_summary();
        let requested = Operation::PreviewPrimerLibrary {
            request: PrimerLibraryPreviewRequest {
                path: path.to_str().unwrap().into(),
                seq_ids: vec!["linear".into(), "circle".into()],
            },
        };
        assert!(LifecycleRequest::Operation(&requested).preserves_project_content());
        assert!(GentleEngine::operation_checkpoint_kind(&requested).is_none());
        let result = engine
            .apply(requested.clone())
            .unwrap()
            .primer_library_preview
            .unwrap();
        let cmd = ShellCommand::Op {
            payload: serde_json::to_string(&requested).unwrap(),
        };
        let shell = execute_shell_command(&mut engine, &cmd).unwrap();
        assert!(!shell.state_changed);
        assert_eq!(
            shell.output["result"]["primer_library_preview"],
            serde_json::to_value(&result).unwrap()
        );
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.history_summary().undo_count, history.undo_count);
        assert_eq!(engine.history_summary().redo_count, history.redo_count);
        assert_eq!(fs::read(path).unwrap(), CSV);
        assert_eq!(result.source_sha256, sha256_hex_bytes(CSV));
        assert_eq!(result.targets[0].seq_id, "linear");
        assert!(!result.targets[0].circular);
        assert!(result.targets[1].circular);
        let [first, alias, rev, repeated, wrap, absent] = result.primers.as_slice() else {
            panic!("expected six input rows")
        };
        assert_eq!(first.description.as_deref(), Some("example, note"));
        assert_eq!(first.labels.as_deref(), Some("test"));
        assert_eq!(first.sequence_5_to_3, "ACCT");
        assert_eq!(first.oligo_id, alias.oligo_id);
        assert_ne!(first.row, alias.row);
        for matched in &first.matches {
            assert_eq!(matched.status, PrimerLibraryMatchStatus::Unique);
            assert_eq!(
                matched.placements,
                [PrimerLibraryPlacement {
                    start_0based: 3,
                    end_0based_exclusive: 7,
                    reverse: false
                }]
            );
        }
        assert_eq!(rev.matches[0].status, PrimerLibraryMatchStatus::Unique);
        assert_eq!(
            rev.matches[0].placements,
            [PrimerLibraryPlacement {
                start_0based: 4,
                end_0based_exclusive: 8,
                reverse: true
            }]
        );
        assert_eq!(
            repeated.matches[0].status,
            PrimerLibraryMatchStatus::Ambiguous
        );
        assert_eq!(
            repeated.matches[0]
                .placements
                .iter()
                .map(|p| p.start_0based)
                .collect::<Vec<_>>(),
            [0, 8]
        );
        assert_eq!(wrap.matches[0].status, PrimerLibraryMatchStatus::Unmatched);
        assert_eq!(wrap.matches[1].status, PrimerLibraryMatchStatus::Unique);
        assert_eq!(
            wrap.matches[1].placements,
            [PrimerLibraryPlacement {
                start_0based: 9,
                end_0based_exclusive: 14,
                reverse: false
            }]
        );
        assert!(
            absent
                .matches
                .iter()
                .all(|hit| hit.status == PrimerLibraryMatchStatus::Unmatched
                    && hit.placements.is_empty())
        );
    }

    #[test]
    fn primer_library_parser_handles_delimiters_and_rejects_bad_rows() {
        let tsv_lf = b"\xef\xbb\xbfSequence\tNAME\nacgu\tExample\n";
        let tsv_crlf = b"\xef\xbb\xbfSequence\tNAME\r\nacgu\tExample\r\n";
        let rows = parse_table(tsv_lf, b'\t').unwrap();
        assert_eq!(rows, parse_table(tsv_crlf, b'\t').unwrap());
        assert_ne!(sha256_hex_bytes(tsv_lf), sha256_hex_bytes(tsv_crlf));
        assert_eq!(rows[0].name, "Example");
        assert_eq!(rows[0].sequence_5_to_3, "ACGT");
        for (invalid, reason) in [
            ("Primer,Sequence\np,ACGT\n", "requires Name and Sequence"),
            ("Name,Sequence,name\na,ACGT,b\n", "nonempty and unique"),
            ("Name,Sequence\np\n", "Invalid primer table"),
            ("Name,Sequence\np,ANNT\n", "unambiguous DNA bases"),
            ("Name,Sequence\n,ACGT\n", "requires a name"),
            ("Name,Sequence\n", "no data rows"),
        ] {
            let error = parse_table(invalid.as_bytes(), b',').unwrap_err();
            assert!(error.message.contains(reason), "{}", error.message);
        }
        assert!(
            parse_table(
                format!("Name,Sequence\n{}", "p,ACGT\n".repeat(MAX_PRIMERS + 1)).as_bytes(),
                b','
            )
            .is_err()
        );
    }

    #[test]
    fn primer_library_palindromes_and_overlapping_hits_are_not_unique() {
        let palindrome = exact_placements(b"CGATATCG", 8, b"ATAT");
        assert_eq!(palindrome.len(), 2);
        assert!(palindrome.iter().all(|hit| hit.start_0based == 2));
        assert!(!palindrome[0].reverse && palindrome[1].reverse);
        let overlap = exact_placements(b"AAAAAA", 6, b"AAA");
        assert_eq!(overlap.len(), 2);
        assert_eq!(overlap[1].start_0based, 1);
        assert!(exact_placements(b"ACNG", 4, b"ACAG").is_empty());
        assert!(exact_placements(b"AAA", 2, b"AAA").is_empty());
    }

    #[test]
    fn primer_library_rejects_missing_or_duplicate_targets_before_reading_input() {
        let mut state = ProjectState::default();
        state
            .sequences
            .insert("a".into(), DNAsequence::from_sequence("ACGT").unwrap());
        let engine = GentleEngine::from_state(state);
        let request = |seq_ids| PrimerLibraryPreviewRequest {
            path: "unread.csv".into(),
            seq_ids,
        };
        for ids in [vec![], vec!["a".into(), "a".into()]] {
            assert!(
                engine
                    .preview_primer_library(request(ids))
                    .unwrap_err()
                    .message
                    .contains("distinct")
            );
        }
        assert!(
            engine
                .preview_primer_library(request(vec!["missing".into()]))
                .unwrap_err()
                .message
                .contains("not loaded")
        );
    }

    #[test]
    fn primer_library_rejects_nonfiles_and_oversized_tables() {
        let root = tempfile::tempdir().unwrap();
        let directory = root.path().join("folder.csv");
        fs::create_dir(&directory).unwrap();
        assert!(
            read_table(&directory)
                .unwrap_err()
                .message
                .contains("regular")
        );
        let oversized = root.path().join("oversized.tsv");
        fs::write(&oversized, vec![b'x'; MAX_FILE_BYTES as usize + 1]).unwrap();
        assert!(
            read_table(&oversized)
                .unwrap_err()
                .message
                .contains("512 KiB")
        );
    }
}
