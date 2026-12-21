//! Bounded, read-only decoding for the local sequence-file preview.

use super::{DNAsequence, parse_embl_records, restore_wrapped_dbsnp_spdi};
use crate::digest_utils::sha256_prefixed_bytes;
use crate::iupac_code::IupacCode;
use anyhow::{Context, Result, bail, ensure};
use gentle_protocol::sequence_file_records::{
    SEQUENCE_FILE_RECORDS_SCHEMA, SequenceFileFormat, SequenceFileRecord,
    SequenceFileRecordsPreview,
};
use std::{
    fs::{self, OpenOptions},
    io::Read,
    path::{Path, PathBuf},
};

const MAX_FILE_BYTES: u64 = 32 * 1024 * 1024;
const MAX_FILE_RECORDS: usize = 256;

pub(crate) type PreviewFormat = SequenceFileFormat;

#[derive(Debug)]
pub(crate) struct SequenceFilePreview {
    #[cfg(any(feature = "desktop-gui", test))]
    pub(crate) path: PathBuf,
    pub(crate) format: PreviewFormat,
    pub(crate) source_sha256: String,
    pub(crate) records: Vec<DNAsequence>,
}

impl SequenceFilePreview {
    #[cfg(any(feature = "desktop-gui", test))]
    pub(crate) const EXTENSIONS: &'static [&'static str] = &[
        "dna", "gb", "gbk", "gbff", "genbank", "embl", "emb", "fa", "fasta", "fna", "fas",
    ];

    fn format_for_path(path: &Path) -> Result<PreviewFormat> {
        match path
            .extension()
            .and_then(|ext| ext.to_str())
            .map(str::to_ascii_lowercase)
            .as_deref()
        {
            Some("dna") => Ok(PreviewFormat::SnapGene),
            Some("gb" | "gbk" | "gbff" | "genbank") => Ok(PreviewFormat::GenBank),
            Some("embl" | "emb") => Ok(PreviewFormat::Embl),
            Some("fa" | "fasta" | "fna" | "fas") => Ok(PreviewFormat::Fasta),
            _ => bail!("Preview supports SnapGene .dna, GenBank, EMBL, and nucleotide FASTA files"),
        }
    }

    pub(crate) fn format_label(format: PreviewFormat) -> &'static str {
        match format {
            PreviewFormat::SnapGene => "SnapGene .dna",
            PreviewFormat::GenBank => "GenBank",
            PreviewFormat::Embl => "EMBL",
            PreviewFormat::Fasta => "FASTA",
        }
    }

    pub(crate) fn load(path: PathBuf) -> Result<Self> {
        Self::read(path, None)
    }

    pub(crate) fn load_verified(path: PathBuf, expected_sha256: &str) -> Result<Self> {
        Self::read(path, Some(expected_sha256))
    }

    /// Decode explicit GenBank/EMBL reference bytes read under the annotation limits.
    pub(crate) fn decode_local_annotation_reference(
        bytes: &[u8],
        path: PathBuf,
        expected_sha256: Option<&str>,
    ) -> Result<Self> {
        let format = Self::format_for_path(&path)?;
        ensure!(
            matches!(format, PreviewFormat::GenBank | PreviewFormat::Embl),
            "Local annotation references must be GenBank or EMBL"
        );
        let source_sha256 = sha256_prefixed_bytes(bytes);
        ensure!(
            expected_sha256.is_none_or(|expected| expected == source_sha256),
            "The local reference has changed since preview; list its records again"
        );
        Ok(Self {
            format,
            source_sha256,
            records: decode_records(format, bytes, &path)?,
            #[cfg(any(feature = "desktop-gui", test))]
            path,
        })
    }

    fn read(path: PathBuf, expected: Option<&str>) -> Result<Self> {
        let format = Self::format_for_path(&path)?;
        let bytes = read_bounded_file(&path)
            .with_context(|| format!("Could not read preview file '{}'", path.display()))?;
        let source_sha256 = sha256_prefixed_bytes(&bytes);
        ensure!(
            expected.is_none_or(|value| value == source_sha256),
            "The sequence file has changed since preview; open a new preview"
        );
        let records = decode_records(format, &bytes, &path).with_context(|| {
            format!(
                "Could not preview {} file '{}'",
                Self::format_label(format),
                path.display()
            )
        })?;
        Ok(Self {
            #[cfg(any(feature = "desktop-gui", test))]
            path,
            format,
            source_sha256,
            records,
        })
    }

    pub(crate) fn record_summary(index: usize, dna: &DNAsequence) -> SequenceFileRecord {
        SequenceFileRecord {
            record_number: index + 1,
            name: dna.name().clone(),
            accession: dna.accession().map(str::to_owned),
            length_bp: dna.len(),
            circular: dna.is_circular(),
            feature_count: dna.features().len(),
        }
    }

    pub(crate) fn summary(&self) -> SequenceFileRecordsPreview {
        SequenceFileRecordsPreview {
            schema: SEQUENCE_FILE_RECORDS_SCHEMA.into(),
            format: self.format,
            source_sha256: self.source_sha256.clone(),
            records: self
                .records
                .iter()
                .enumerate()
                .map(|(index, dna)| Self::record_summary(index, dna))
                .collect(),
        }
    }
}

fn read_bounded_file(path: &Path) -> Result<Vec<u8>> {
    ensure!(
        fs::metadata(path)?.is_file(),
        "Preview requires a regular file"
    );
    let mut options = OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        // A FIFO swapped in after the path check must not block open().
        options.custom_flags(libc::O_NONBLOCK);
    }
    let file = options.open(path)?;
    let metadata = file.metadata()?;
    ensure!(metadata.is_file(), "Preview requires a regular file");
    ensure!(
        metadata.len() <= MAX_FILE_BYTES,
        "Preview is limited to 32 MiB per file"
    );

    let mut bytes = Vec::new();
    file.take(MAX_FILE_BYTES + 1).read_to_end(&mut bytes)?;
    ensure!(
        (bytes.len() as u64) <= MAX_FILE_BYTES,
        "Preview is limited to 32 MiB per file"
    );
    Ok(bytes)
}

/// Decode the same single annotated record as the preview, from already verified bytes.
pub(crate) fn decode_annotated_record(bytes: &[u8], path: &Path) -> Result<DNAsequence> {
    let format = SequenceFilePreview::format_for_path(path)?;
    ensure!(
        format != PreviewFormat::Fasta,
        "Expected an annotated sequence format"
    );
    let mut records = decode_records(format, bytes, path)?;
    ensure!(
        records.len() == 1,
        "Expected only one record in the annotated file"
    );
    Ok(records.remove(0))
}

fn decode_records(format: PreviewFormat, bytes: &[u8], path: &Path) -> Result<Vec<DNAsequence>> {
    let records = match format {
        PreviewFormat::SnapGene => {
            let parsed = snapgene_reader::parse_bytes(bytes)?;
            vec![DNAsequence::from_parsed_snapgene(
                &parsed,
                &path.to_string_lossy(),
            )?]
        }
        PreviewFormat::GenBank => {
            let count = check_text_records(std::str::from_utf8(bytes)?, "LOCUS ")?;
            let parsed = gb_io::reader::SeqReader::new(bytes)
                .map(|record| {
                    let mut seq = record?;
                    restore_wrapped_dbsnp_spdi(&mut seq);
                    Ok(DNAsequence::from_genbank_seq(seq))
                })
                .collect::<Result<Vec<_>>>()?;
            ensure!(
                parsed.len() == count,
                "GenBank parser did not return every framed record"
            );
            parsed
        }
        PreviewFormat::Embl => {
            let text = std::str::from_utf8(bytes)?;
            let count = check_text_records(text, "ID ")?;
            let parsed = parse_embl_records(text)?;
            ensure!(
                parsed.len() == count,
                "EMBL parser did not return every framed record"
            );
            parsed
                .into_iter()
                .map(DNAsequence::from_genbank_seq)
                .collect()
        }
        PreviewFormat::Fasta => {
            let text = std::str::from_utf8(bytes)?;
            let start = text.trim_start_matches(|c| matches!(c, '\n' | '\r'));
            ensure!(start.starts_with('>'), "Missing FASTA record header");
            let mut records = Vec::new();
            for record in bio::io::fasta::Reader::new(start.as_bytes()).records() {
                ensure!(
                    records.len() < MAX_FILE_RECORDS,
                    "Preview supports up to 256 records per file"
                );
                let record = record?;
                ensure!(!record.id().is_empty(), "Missing FASTA record name");
                records.push(DNAsequence::from_fasta_record(&record));
            }
            records
        }
    };
    ensure!(!records.is_empty(), "No sequence records found");
    for (index, dna) in records.iter().enumerate() {
        ensure!(!dna.is_empty(), "Record {} has no sequence data", index + 1);
        ensure!(
            !dna.is_protein_sequence()
                && dna
                    .forward_bytes()
                    .iter()
                    .copied()
                    .all(IupacCode::is_valid_letter),
            "Record {} contains non-nucleotide letters",
            index + 1
        );
    }
    Ok(records)
}

fn check_text_records(text: &str, header: &str) -> Result<usize> {
    let mut in_record = false;
    let mut count = 0;
    for line in text.lines().filter(|line| !line.trim().is_empty()) {
        if !in_record {
            ensure!(line.starts_with(header), "Expected {header}record header");
            count += 1;
            ensure!(
                count <= MAX_FILE_RECORDS,
                "Preview supports up to 256 records per file"
            );
            in_record = true;
        } else {
            ensure!(!line.starts_with(header), "Missing // record terminator");
            if line.trim() == "//" {
                in_record = false;
            }
        }
    }
    ensure!(count > 0, "Missing {header}record header");
    ensure!(!in_record, "Missing // record terminator");
    Ok(count)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::{Engine, GentleEngine, Operation};
    use crate::engine_shell::{ShellCommand, execute_shell_command};
    use gentle_protocol::sequence_file_records::{
        ExportSequenceFileRecordRequest, ImportSequenceFileRecordsRequest,
    };

    // Reuse the documented, synthetic import-parity fixtures, including the
    // hand-crafted SnapGene packet stream in snapgene-reader/tests/data.
    const GENBANK: &str = include_str!("../../test_files/fixtures/import_parity/toy.small.gb");
    const EMBL: &str = include_str!("../../test_files/fixtures/import_parity/toy.small.embl");
    const SNAPGENE: &[u8] =
        include_bytes!("../../packages/snapgene-reader/tests/data/toy.small.dna");

    fn write_input(dir: &Path, extension: &str, bytes: &[u8]) -> PathBuf {
        let path = dir.join(format!("toy sample's \u{03b1}.{extension}"));
        fs::write(&path, bytes).unwrap();
        path
    }

    fn export_op(source: &Path, digest: &str, number: usize, output: &Path) -> Operation {
        Operation::ExportSequenceFileRecord {
            request: Box::new(ExportSequenceFileRecordRequest {
                path: source.to_str().unwrap().into(),
                expected_sha256: digest.into(),
                record_number: number,
                output: output.to_str().unwrap().into(),
                enzyme_set: None,
            }),
        }
    }

    #[test]
    fn sequence_file_export_uses_position_and_preserves_annotations_and_topology() {
        use crate::engine::{DisplaySettings, LifecycleRequest};
        use crate::render_export::{export_circular_svg, export_linear_svg};

        let dir = tempfile::tempdir().unwrap();
        // Same name and accession on purpose. The second record differs in
        // topology, sequence and a reverse-strand annotation.
        let second = GENBANK
            .replace("linear", "circular")
            .replace("toyB", "secondB")
            .replace("atggccattg", "ctggccattg")
            .replace("complement(60..90)", "complement(join(110..120,1..12))");
        let text = format!("{GENBANK}\n{second}");
        let source = write_input(dir.path(), "gbff", text.as_bytes());
        let preview = SequenceFilePreview::load(source.clone()).unwrap();
        let mut engine = GentleEngine::new();
        let before = serde_json::to_value(engine.state()).unwrap();
        for (index, dna) in preview.records.iter().enumerate() {
            let number = index + 1;
            assert_eq!(dna.is_circular(), index == 1);
            for ext in ["svg", "gb", "embl"] {
                let path = dir.path().join(format!("record {number}.{ext}"));
                let op = export_op(&source, &preview.source_sha256, number, &path);
                assert!(LifecycleRequest::Operation(&op).preserves_project_content());
                let result = engine.apply(op).unwrap();
                assert!(result.created_seq_ids.is_empty() && result.changed_seq_ids.is_empty());
                let receipt = result.sequence_file_record_export.unwrap();
                assert_eq!(receipt.source_sha256, preview.source_sha256);
                assert_eq!(receipt.record, preview.summary().records[index]);
                let bytes = fs::read(&path).unwrap();
                assert_eq!(receipt.output_sha256, sha256_prefixed_bytes(&bytes));
                if ext == "svg" {
                    let display = DisplaySettings {
                        show_tfbs: true,
                        show_gc_contents: false,
                        show_restriction_enzymes: false,
                        ..Default::default()
                    };
                    let expected = if index == 1 {
                        export_circular_svg(dna, &display)
                    } else {
                        export_linear_svg(dna, &display)
                    };
                    assert_eq!(bytes, expected.as_bytes());
                } else {
                    let exported = SequenceFilePreview::load(path).unwrap();
                    assert_eq!(exported.records.len(), 1);
                    let copy = &exported.records[0];
                    assert_eq!(
                        copy.forward_bytes().to_ascii_uppercase(),
                        dna.forward_bytes().to_ascii_uppercase()
                    );
                    assert_eq!(copy.is_circular(), dna.is_circular());
                    assert_eq!(copy.features().len(), dna.features().len());
                    assert_eq!(
                        copy.features()[2].location.to_gb_format(),
                        dna.features()[2].location.to_gb_format()
                    );
                    assert_eq!(copy.features()[2].qualifiers, dna.features()[2].qualifiers);
                }
            }
        }
        assert_eq!(fs::read(&source).unwrap(), text.as_bytes());
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.undo_available(), 0);
    }

    #[test]
    fn sequence_file_export_accepts_snapgene_and_embl_and_keeps_redo() {
        let dir = tempfile::tempdir().unwrap();
        for (ext, bytes) in [("dna", SNAPGENE), ("embl", EMBL.as_bytes())] {
            let source = write_input(dir.path(), ext, bytes);
            let digest = sha256_prefixed_bytes(bytes);
            let mut engine = GentleEngine::new();
            engine
                .apply(Operation::ImportSequenceFileRecords {
                    request: ImportSequenceFileRecordsRequest {
                        path: source.to_str().unwrap().into(),
                        expected_sha256: digest.clone(),
                        record_numbers: vec![1],
                    },
                })
                .unwrap();
            engine.undo_last_operation().unwrap();
            let before = serde_json::to_value(engine.state()).unwrap();
            let output = dir.path().join(format!("from-{ext}.gbk"));
            engine
                .apply(export_op(&source, &digest, 1, &output))
                .unwrap();
            let copy = SequenceFilePreview::load(output).unwrap();
            assert_eq!(copy.records[0].len(), 120);
            assert!(
                copy.records[0]
                    .features()
                    .iter()
                    .any(|f| f.location.to_gb_format() == "complement(60..90)")
            );
            assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
            assert_eq!((engine.undo_available(), engine.redo_available()), (0, 1));
            engine.redo_last_operation().unwrap();
            assert_eq!(engine.state().sequences.len(), 1);
        }
    }

    #[test]
    fn sequence_file_export_refuses_changed_or_partial_input_and_protected_destinations() {
        let dir = tempfile::tempdir().unwrap();
        let source = write_input(dir.path(), "gb", GENBANK.as_bytes());
        let digest = sha256_prefixed_bytes(GENBANK.as_bytes());
        let output = dir.path().join("result.svg");
        let mut engine = GentleEngine::new();
        for number in [0, 2, usize::MAX] {
            assert!(
                engine
                    .apply(export_op(&source, &digest, number, &output))
                    .is_err()
            );
            assert!(!output.exists());
        }
        let changed = GENBANK.replace("\r\n", "\n").replace('\n', "\r\n");
        let changed = if changed == GENBANK {
            changed.replace("\r\n", "\n")
        } else {
            changed
        };
        fs::write(&source, changed).unwrap();
        let error = engine
            .apply(export_op(&source, &digest, 1, &output))
            .unwrap_err();
        assert!(error.message.contains("changed since preview"));
        let broken = format!("{GENBANK}\nLOCUS       BROKEN\n");
        fs::write(&source, &broken).unwrap();
        assert!(
            engine
                .apply(export_op(
                    &source,
                    &sha256_prefixed_bytes(broken.as_bytes()),
                    1,
                    &output
                ))
                .is_err()
        );
        assert!(!output.exists());
        fs::write(&source, GENBANK).unwrap();
        let reserved = dir.path().join("reserved.gb");
        engine.set_host_project_path(Some(&reserved)).unwrap();
        let invalid = dir.path().join("not-supported.dna");
        fs::write(&output, "preserve").unwrap();
        for path in [&source, &output, &reserved, &invalid] {
            assert!(engine.apply(export_op(&source, &digest, 1, path)).is_err());
        }
        assert!(!reserved.exists() && !invalid.exists());
        assert_eq!(fs::read(&source).unwrap(), GENBANK.as_bytes());
        assert_eq!(fs::read(&output).unwrap(), b"preserve");

        // A semicolon is valid in a FASTA identifier, not in EMBL's ID field.
        // Do not silently rename the record or leave a partial output file.
        let fasta = write_input(dir.path(), "fa", b">sample;1\nACGT\n");
        let preview = SequenceFilePreview::load(fasta.clone()).unwrap();
        let embl = dir.path().join("unrepresentable.embl");
        let error = engine
            .apply(export_op(&fasta, &preview.source_sha256, 1, &embl))
            .unwrap_err();
        assert!(error.message.contains("EMBL record identifier"));
        assert!(!embl.exists());
    }

    #[test]
    fn sequence_preview_preserves_bases_topology_and_reverse_features_across_formats() {
        let dir = tempfile::tempdir().unwrap();
        let snapgene_path = write_input(dir.path(), "DNA", SNAPGENE);
        let snapgene = SequenceFilePreview::load(snapgene_path.clone()).unwrap();
        assert_eq!(snapgene.path, snapgene_path);
        assert_eq!(snapgene.format, PreviewFormat::SnapGene);
        assert_eq!(snapgene.records[0].len(), 120);
        assert!(!snapgene.records[0].is_circular());
        assert!(
            snapgene.records[0]
                .features()
                .iter()
                .any(|feature| feature.location.to_gb_format() == "complement(60..90)")
        );

        for (extension, format, text) in [
            ("gbff", PreviewFormat::GenBank, GENBANK),
            ("embl", PreviewFormat::Embl, EMBL),
        ] {
            for crlf in [false, true] {
                let lf = text.replace("\r\n", "\n");
                let bytes = if crlf { lf.replace('\n', "\r\n") } else { lf }.into_bytes();
                let path = write_input(dir.path(), extension, &bytes);
                let preview = SequenceFilePreview::load(path.clone()).unwrap();
                assert_eq!(preview.path, path);
                assert_eq!(preview.format, format);
                assert_eq!(
                    preview.records[0].forward_bytes().to_ascii_uppercase(),
                    snapgene.records[0].forward_bytes().to_ascii_uppercase()
                );
                assert!(!preview.records[0].is_circular());
                assert_eq!(preview.records[0].features().len(), 4);
                let feature = &preview.records[0].features()[2];
                assert_eq!(feature.location.to_gb_format(), "complement(60..90)");
                assert!(
                    feature
                        .qualifiers
                        .iter()
                        .any(|(key, value)| key == "gene" && value.as_deref() == Some("toyB"))
                );
                // A live preview does not hold a source handle or rewrite bytes.
                let moved = path.with_extension("moved");
                fs::rename(&path, &moved).unwrap();
                assert_eq!(fs::read(&moved).unwrap(), bytes);
                fs::remove_file(moved).unwrap();
            }
        }
        assert_eq!(fs::read(snapgene_path).unwrap(), SNAPGENE);
    }

    #[test]
    fn sequence_preview_preserves_circular_compound_locations() {
        let dir = tempfile::tempdir().unwrap();
        for (extension, text) in [("gbk", GENBANK), ("emb", EMBL)] {
            let text = text
                .replace("linear", "circular")
                .replace("complement(60..90)", "complement(join(110..120,1..12))");
            let path = write_input(dir.path(), extension, text.as_bytes());
            let preview = SequenceFilePreview::load(path).unwrap();
            assert!(preview.records[0].is_circular());
            assert_eq!(
                preview.records[0].features()[2].location.to_gb_format(),
                "complement(join(110..120,1..12))"
            );
        }
    }

    #[test]
    fn sequence_preview_lists_multi_record_files_without_changing_legacy_import() {
        let dir = tempfile::tempdir().unwrap();
        for (extension, text, last_name) in [
            (
                "gb",
                format!(
                    "{}\n{}",
                    GENBANK,
                    GENBANK.replace("TOY_SMALL_120", "SECOND_120")
                ),
                "SECOND_120",
            ),
            (
                "embl",
                include_str!("../../test_files/fixtures/import_parity/toy.multi.embl").into(),
                "TOY_MULTI_B",
            ),
        ] {
            let path = write_input(dir.path(), extension, text.as_bytes());
            let preview = SequenceFilePreview::load(path.clone()).unwrap();
            assert_eq!(preview.records.len(), 2);
            assert_eq!(preview.records[1].name().as_deref(), Some(last_name));
            assert_eq!(preview.summary().records[1].record_number, 2);
            assert!(decode_annotated_record(text.as_bytes(), &path).is_err());
            let imported = super::super::load_from_file(path.to_str().unwrap()).unwrap();
            assert_eq!(imported.name().as_deref(), Some(last_name));
            assert_eq!(fs::read(path).unwrap(), text.as_bytes());
        }
    }

    #[test]
    fn sequence_preview_refuses_broken_framing_binary_and_other_formats() {
        let dir = tempfile::tempdir().unwrap();
        for (extension, bytes) in [
            ("embl", EMBL.split("//").next().unwrap().as_bytes()),
            ("gb", GENBANK.split("//").next().unwrap().as_bytes()),
            ("embl", b"SQ   Sequence 4 BP;\n     acgt\n//\n".as_slice()),
            ("gb", EMBL.as_bytes()),
            ("dna", &SNAPGENE[..SNAPGENE.len() - 1]),
            ("fasta", b">toy\nMEEP\n".as_slice()),
            ("fasta", b">toy\nACGT\n>empty\n".as_slice()),
            ("txt", b">toy\nACGT\n".as_slice()),
        ] {
            let path = write_input(dir.path(), extension, bytes);
            assert!(
                SequenceFilePreview::load(path.clone()).is_err(),
                "{}",
                path.display()
            );
            assert_eq!(fs::read(path).unwrap(), bytes);
        }
    }

    #[test]
    fn sequence_preview_refuses_oversized_and_non_regular_files() {
        let dir = tempfile::tempdir().unwrap();
        let large = dir.path().join("large.gb");
        fs::File::create(&large)
            .unwrap()
            .set_len(MAX_FILE_BYTES + 1)
            .unwrap();
        let error = SequenceFilePreview::load(large).unwrap_err();
        assert!(format!("{error:#}").contains("32 MiB"), "{error:#}");
        let directory = dir.path().join("directory.dna");
        fs::create_dir(&directory).unwrap();
        let error = SequenceFilePreview::load(directory).unwrap_err();
        assert!(format!("{error:#}").contains("regular file"), "{error:#}");
    }

    #[test]
    fn sequence_preview_picker_extensions_match_the_reader() {
        for extension in SequenceFilePreview::EXTENSIONS {
            assert!(
                SequenceFilePreview::format_for_path(Path::new(&format!("sample.{extension}")))
                    .is_ok()
            );
        }
    }

    #[test]
    fn sequence_file_records_preview_and_import_are_bound_and_undoable() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_input(
            dir.path(),
            "fasta",
            b">same\r\nAACCGG\r\n>skip\r\nGATC\r\n>same\r\nTTAAAGC\r\n",
        );
        let bytes = fs::read(&path).unwrap();
        let path = path.to_str().unwrap();
        let mut engine = GentleEngine::new();
        let before = serde_json::to_value(engine.state()).unwrap();

        let result = execute_shell_command(
            &mut engine,
            &ShellCommand::Op {
                payload: serde_json::to_string(&Operation::PreviewSequenceFileRecords {
                    path: path.into(),
                })
                .unwrap(),
            },
        )
        .unwrap();
        assert!(!result.state_changed);
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.undo_available(), 0);
        let preview: SequenceFileRecordsPreview = serde_json::from_value(
            result.output["result"]["sequence_file_records_preview"].clone(),
        )
        .unwrap();
        assert_eq!(preview.source_sha256, sha256_prefixed_bytes(&bytes));
        assert_eq!(
            preview
                .records
                .iter()
                .map(|row| row.length_bp)
                .collect::<Vec<_>>(),
            [6, 4, 7]
        );
        let import = |record_numbers: Vec<usize>| Operation::ImportSequenceFileRecords {
            request: ImportSequenceFileRecordsRequest {
                path: path.into(),
                expected_sha256: preview.source_sha256.clone(),
                record_numbers,
            },
        };
        fs::write(
            path,
            bytes
                .iter()
                .copied()
                .filter(|byte| *byte != b'\r')
                .collect::<Vec<_>>(),
        )
        .unwrap();
        assert!(
            engine
                .apply(import(vec![1]))
                .unwrap_err()
                .message
                .contains("changed since preview")
        );
        fs::write(path, &bytes).unwrap();
        for invalid in [vec![], vec![0], vec![1, 1], vec![1, 4]] {
            assert!(engine.apply(import(invalid)).is_err());
            assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
            assert_eq!(engine.undo_available(), 0);
        }
        let command = ShellCommand::Op {
            payload: serde_json::to_string(&import(vec![3, 1])).unwrap(),
        };
        let output = execute_shell_command(&mut engine, &command).unwrap();
        assert!(output.state_changed);
        let ids = output.output["result"]["created_seq_ids"]
            .as_array()
            .unwrap();
        assert_eq!(ids.len(), 2);
        for (index, bases) in [b"AACCGG".as_slice(), b"TTAAAGC"].into_iter().enumerate() {
            let dna = &engine.state().sequences[ids[index].as_str().unwrap()];
            assert_eq!(dna.name().as_deref(), Some("same"));
            assert_eq!(dna.forward_bytes(), bases);
        }
        assert_eq!(engine.state().sequences.len(), 2);
        assert_eq!(engine.undo_available(), 1);
        let after = serde_json::to_value(engine.state()).unwrap();
        engine.undo_last_operation().unwrap();
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        engine.redo_last_operation().unwrap();
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), after);
        assert_eq!(fs::read(path).unwrap(), bytes);
    }

    #[test]
    fn sequence_file_records_refuse_truncated_late_records_and_record_limit() {
        let dir = tempfile::tempdir().unwrap();
        let missing_end = format!("{GENBANK}\n{}", GENBANK.trim_end().trim_end_matches("//"));
        let gb = write_input(dir.path(), "gb", missing_end.as_bytes());
        assert!(format!("{:#}", SequenceFilePreview::load(gb).unwrap_err()).contains("terminator"));
        let fasta = write_input(
            dir.path(),
            "fa",
            ">duplicate\nACGT\n".repeat(256).as_bytes(),
        );
        assert_eq!(
            SequenceFilePreview::load(fasta.clone())
                .unwrap()
                .records
                .len(),
            256
        );
        fs::write(&fasta, ">duplicate\nACGT\n".repeat(257)).unwrap();
        assert!(format!("{:#}", SequenceFilePreview::load(fasta).unwrap_err()).contains("256"));
    }

    #[test]
    fn sequence_file_records_import_preserves_selected_annotation_and_topology() {
        let dir = tempfile::tempdir().unwrap();
        let circular = GENBANK
            .replace("TOY_SMALL_120", "CIRCULAR_120")
            .replace("linear", "circular")
            .replace("complement(60..90)", "complement(join(110..120,1..12))");
        let first = GENBANK.replace(
            "ACCESSION   TOY000001",
            "ACCESSION   TOY000001 REGION: 101..220",
        );
        let source = format!("{first}\n{circular}");
        let path = write_input(dir.path(), "gbff", source.as_bytes());
        let mut engine = GentleEngine::new();
        let imported = engine
            .apply(Operation::ImportSequenceFileRecords {
                request: ImportSequenceFileRecordsRequest {
                    path: path.to_str().unwrap().into(),
                    expected_sha256: sha256_prefixed_bytes(source.as_bytes()),
                    record_numbers: vec![2],
                },
            })
            .unwrap();
        assert_eq!(imported.created_seq_ids.len(), 1);
        assert_eq!(engine.state().sequences.len(), 1);
        let selected = &engine.state().sequences[&imported.created_seq_ids[0]];
        assert_eq!(selected.name().as_deref(), Some("CIRCULAR_120"));
        assert!(selected.is_circular());
        assert!(engine.list_sequences_with_genome_anchor().is_empty());
        assert_eq!(
            selected.features()[2].location.to_gb_format(),
            "complement(join(110..120,1..12))"
        );
    }
}
