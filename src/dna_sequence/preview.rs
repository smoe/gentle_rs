//! Bounded, read-only decoding for the local sequence-file preview.

use super::{DNAsequence, parse_embl_records, restore_wrapped_dbsnp_spdi};
use crate::iupac_code::IupacCode;
use anyhow::{Context, Result, bail, ensure};
use std::path::Path;
#[cfg(any(feature = "desktop-gui", test))]
use std::{
    fs::{self, OpenOptions},
    io::Read,
    path::PathBuf,
};

#[cfg(any(feature = "desktop-gui", test))]
const MAX_FILE_BYTES: u64 = 32 * 1024 * 1024;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PreviewFormat {
    SnapGene,
    GenBank,
    Embl,
}

impl PreviewFormat {
    #[cfg(any(feature = "desktop-gui", test))]
    pub(crate) const EXTENSIONS: &'static [&'static str] =
        &["dna", "gb", "gbk", "gbff", "genbank", "embl", "emb"];

    fn for_path(path: &Path) -> Result<Self> {
        match path
            .extension()
            .and_then(|ext| ext.to_str())
            .map(str::to_ascii_lowercase)
            .as_deref()
        {
            Some("dna") => Ok(Self::SnapGene),
            Some("gb" | "gbk" | "gbff" | "genbank") => Ok(Self::GenBank),
            Some("embl" | "emb") => Ok(Self::Embl),
            _ => bail!("Preview supports only SnapGene .dna, GenBank, and EMBL files"),
        }
    }

    #[cfg(any(feature = "desktop-gui", test))]
    pub(crate) fn label(self) -> &'static str {
        match self {
            Self::SnapGene => "SnapGene .dna",
            Self::GenBank => "GenBank",
            Self::Embl => "EMBL",
        }
    }
}

#[cfg(any(feature = "desktop-gui", test))]
#[derive(Debug)]
pub(crate) struct SequenceFilePreview {
    pub(crate) path: PathBuf,
    pub(crate) format: PreviewFormat,
    pub(crate) dna: DNAsequence,
}

#[cfg(any(feature = "desktop-gui", test))]
impl SequenceFilePreview {
    pub(crate) fn load(path: PathBuf) -> Result<Self> {
        let format = PreviewFormat::for_path(&path)?;
        let bytes = read_bounded_file(&path)
            .with_context(|| format!("Could not read preview file '{}'", path.display()))?;
        let dna = decode(format, &bytes, &path).with_context(|| {
            format!(
                "Could not preview {} file '{}'",
                format.label(),
                path.display()
            )
        })?;
        Ok(Self { path, format, dna })
    }
}

#[cfg(any(feature = "desktop-gui", test))]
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
    decode(PreviewFormat::for_path(path)?, bytes, path)
}

fn decode(format: PreviewFormat, bytes: &[u8], path: &Path) -> Result<DNAsequence> {
    let dna = match format {
        PreviewFormat::SnapGene => {
            let parsed = snapgene_reader::parse_bytes(bytes)?;
            DNAsequence::from_parsed_snapgene(&parsed, &path.to_string_lossy())?
        }
        PreviewFormat::GenBank => {
            check_text_record(std::str::from_utf8(bytes)?, "LOCUS ")?;
            let mut records = gb_io::reader::SeqReader::new(bytes);
            let mut seq = records
                .next()
                .transpose()?
                .context("No GenBank record found")?;
            ensure!(
                records.next().transpose()?.is_none(),
                "Preview supports only one record per file"
            );
            restore_wrapped_dbsnp_spdi(&mut seq);
            DNAsequence::from_genbank_seq(seq)
        }
        PreviewFormat::Embl => {
            let text = std::str::from_utf8(bytes)?;
            check_text_record(text, "ID ")?;
            let mut records = parse_embl_records(text)?.into_iter();
            let seq = records.next().context("No EMBL record found")?;
            ensure!(
                records.next().is_none(),
                "Preview supports only one record per file"
            );
            DNAsequence::from_genbank_seq(seq)
        }
    };
    ensure!(!dna.is_empty(), "Record has no sequence data");
    ensure!(
        dna.forward_bytes()
            .iter()
            .copied()
            .all(IupacCode::is_valid_letter),
        "Record contains non-nucleotide letters"
    );
    Ok(dna)
}

fn check_text_record(text: &str, header: &str) -> Result<()> {
    // The import readers also accept streams or partial framing. The preview
    // must not show just one record from a larger or truncated file.
    let mut lines = text.lines().filter(|line| !line.trim().is_empty());
    ensure!(
        lines.next().is_some_and(|line| line.starts_with(header)),
        "Missing {header}record header"
    );
    while let Some(line) = lines.next() {
        ensure!(
            !line.starts_with(header),
            "Preview supports only one record per file"
        );
        if line.trim() == "//" {
            if let Some(trailing) = lines.next() {
                if trailing.starts_with(header) {
                    bail!("Preview supports only one record per file");
                }
                bail!("Unexpected content after the record terminator");
            }
            return Ok(());
        }
    }
    bail!("Missing // record terminator")
}

#[cfg(test)]
mod tests {
    use super::*;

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

    #[test]
    fn sequence_preview_preserves_bases_topology_and_reverse_features_across_formats() {
        let dir = tempfile::tempdir().unwrap();
        let snapgene_path = write_input(dir.path(), "DNA", SNAPGENE);
        let snapgene = SequenceFilePreview::load(snapgene_path.clone()).unwrap();
        assert_eq!(snapgene.path, snapgene_path);
        assert_eq!(snapgene.format, PreviewFormat::SnapGene);
        assert_eq!(snapgene.dna.len(), 120);
        assert!(!snapgene.dna.is_circular());
        assert!(
            snapgene
                .dna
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
                    preview.dna.forward_bytes().to_ascii_uppercase(),
                    snapgene.dna.forward_bytes().to_ascii_uppercase()
                );
                assert!(!preview.dna.is_circular());
                assert_eq!(preview.dna.features().len(), 4);
                let feature = &preview.dna.features()[2];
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
            assert!(preview.dna.is_circular());
            assert_eq!(
                preview.dna.features()[2].location.to_gb_format(),
                "complement(join(110..120,1..12))"
            );
        }
    }

    #[test]
    fn sequence_preview_refuses_multi_record_files_without_changing_import() {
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
            let error = SequenceFilePreview::load(path.clone()).unwrap_err();
            assert!(
                format!("{error:#}").contains("only one record"),
                "{error:#}"
            );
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
            ("fasta", b">toy\nACGT\n".as_slice()),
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
        for extension in PreviewFormat::EXTENSIONS {
            assert!(PreviewFormat::for_path(Path::new(&format!("sample.{extension}"))).is_ok());
        }
    }
}
