//! Export one verified file record without importing it into a project.

use super::{DisplaySettings, EngineError, GentleEngine};
use crate::{
    digest_utils::sha256_prefixed_bytes,
    dna_sequence::preview::SequenceFilePreview,
    render_export::{export_circular_svg, export_linear_svg},
};
use gentle_protocol::sequence_file_records::{
    ExportSequenceFileRecordRequest, SequenceFileExportFormat, SequenceFileRecordExport,
};
use std::path::Path;

impl GentleEngine {
    pub(super) fn export_sequence_file_record(
        &self,
        request: ExportSequenceFileRecordRequest,
    ) -> Result<SequenceFileRecordExport, EngineError> {
        let output_format = Path::new(&request.output)
            .extension()
            .and_then(|ext| ext.to_str())
            .and_then(SequenceFileExportFormat::from_extension)
            .ok_or_else(|| {
                EngineError::invalid_input(
                    "Choose a new .svg, .gb, .gbk, .genbank, .embl or .emb file",
                )
            })?;
        let index = request
            .record_number
            .checked_sub(1)
            .ok_or_else(|| EngineError::invalid_input("Record numbers start at 1"))?;
        let destination = self.json_report_destination(&request.output, "sequence_file_export")?;
        // Verify and decode the same bytes. Do not select by a possibly duplicated
        // name or re-open the file through the single-record import path.
        let enzyme_set = request
            .enzyme_set
            .as_deref()
            .map(|name| {
                if output_format != SequenceFileExportFormat::Svg {
                    return Err(EngineError::invalid_input(
                        "--enzyme-set is only available for SVG maps",
                    ));
                }
                self.state
                    .display
                    .restriction_display_sets
                    .named(name)
                    .cloned()
                    .ok_or_else(|| {
                        EngineError::invalid_input(format!(
                            "Unknown restriction display set '{name}'"
                        ))
                    })
            })
            .transpose()?;
        let mut preview =
            SequenceFilePreview::load_verified(request.path.into(), &request.expected_sha256)
                .map_err(|error| EngineError::invalid_input(format!("{error:#}")))?;
        let dna = preview.records.get_mut(index).ok_or_else(|| {
            EngineError::invalid_input("The requested record number is not present in the file")
        })?;
        let document = match output_format {
            SequenceFileExportFormat::Svg => {
                let mut display = DisplaySettings {
                    show_gc_contents: false,
                    show_restriction_enzymes: false,
                    show_tfbs: true,
                    ..Default::default()
                };
                if let Some(set) = &enzyme_set {
                    super::prepare_file_map(dna, set)?;
                    display.show_restriction_enzymes = true;
                    display.restriction_enzyme_display_mode =
                        super::RestrictionEnzymeDisplayMode::PreferredOnly;
                    display.restriction_display_sets.selection =
                        super::RestrictionDisplayChoice::Custom {
                            enzymes: set.enzymes.clone(),
                        };
                }
                if dna.is_circular() {
                    export_circular_svg(dna, &display)
                } else {
                    export_linear_svg(dna, &display)
                }
            }
            SequenceFileExportFormat::GenBank => dna.to_genbank_string().map_err(|error| {
                EngineError::invalid_input(format!(
                    "Cannot export this record as GenBank: {error:#}"
                ))
            })?,
            SequenceFileExportFormat::Embl => dna.to_embl_string().map_err(|error| {
                EngineError::invalid_input(format!("Cannot export this record as EMBL: {error:#}"))
            })?,
        };
        let receipt = SequenceFileRecordExport {
            schema: "gentle.sequence_file_record_export.v1".into(),
            record: SequenceFilePreview::record_summary(index, dna),
            source_format: preview.format,
            source_sha256: preview.source_sha256,
            output: request.output,
            output_format,
            output_sha256: sha256_prefixed_bytes(document.as_bytes()),
            enzyme_set,
        };
        destination.write_text(&document)?;
        Ok(receipt)
    }
}
