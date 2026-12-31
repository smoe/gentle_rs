//! Self-contained G9 comparisons: bind exact inputs and view settings, not derived cells.

use super::*;
use crate::digest_utils::sha256_prefixed_bytes;
use std::io::{BufReader, Read};

#[cfg(test)]
#[path = "gene_set_heatmap_comparison_tests.rs"]
mod tests;

pub(super) const MAX_REPORT_BYTES: u64 = 256 * 1024 * 1024;
// An embedded JSON string can double quotes and backslashes. Allow bounded header space.
const MAX_FILE_BYTES: u64 = 2 * MAX_REPORT_BYTES + 1024 * 1024;

pub(super) fn read_file(path: &Path, remaining: u64) -> Result<Arc<String>, String> {
    if !path.is_file() {
        return Err("Expected a local JSON file".into());
    }
    let mut raw = Vec::new();
    std::fs::File::open(path)
        .and_then(|f| f.take(remaining + 1).read_to_end(&mut raw))
        .map_err(|e| e.to_string())?;
    if raw.len() as u64 > remaining {
        return Err("Combined report size exceeds 256 MiB".into());
    }
    String::from_utf8(raw)
        .map(Arc::new)
        .map_err(|e| e.to_string())
}

fn manifest_digest(comparison: &HeatmapComparison) -> Result<String, String> {
    let identities: Vec<_> = comparison
        .reports
        .iter()
        .map(|column| (&column.input, &column.sha256))
        .collect();
    serde_json::to_vec(&(
        &comparison.schema,
        comparison.metric,
        comparison.scale_max,
        identities,
    ))
    .map(|bytes| sha256_prefixed_bytes(&bytes))
    .map_err(|e| e.to_string())
}

impl GentleEngine {
    /// Also enforce the common byte ceiling while accumulating direct inspector results.
    pub fn check_heatmap_addition(
        sources: &[HeatmapSource],
        new: &SavedHeatmapInput,
    ) -> Result<(), String> {
        let mut size = new.report_json.len() as u64;
        for source in sources {
            if let HeatmapSource::Snapshot(saved) = source {
                if saved.sha256 == new.sha256 {
                    return Err("This report is already in the comparison.".into());
                }
                size = size.saturating_add(saved.report_json.len() as u64);
            }
        }
        if size > MAX_REPORT_BYTES || sources.len() >= 64 {
            return Err("A comparison supports up to 64 reports and 256 MiB in total.".into());
        }
        Ok(())
    }

    /// Capture the typed inspector result, not a path to a potentially changed source.
    pub fn snapshot_group_report(
        report: &GeneSetGroupsReport,
        label: String,
    ) -> Result<SavedHeatmapInput, String> {
        if report.groups.is_empty() {
            return Err("Selection only: compare with named groups first".into());
        }
        let json = serde_json::to_string(report).map_err(|e| e.to_string())?;
        if json.len() as u64 > MAX_REPORT_BYTES {
            return Err("Report exceeds 256 MiB".into());
        }
        Ok(SavedHeatmapInput {
            input: HeatmapInput {
                label,
                path: "Gene Set Inspector (snapshot)".into(),
            },
            sha256: sha256_prefixed_bytes(json.as_bytes()),
            report_json: Arc::new(json),
        })
    }

    /// Validate mixed sources with the ordinary G7 consumer and retain exactly what it read.
    pub fn compare_heatmap_sources(
        sources: &[HeatmapSource],
        metric: HeatmapMetric,
        scale_max: Option<f64>,
    ) -> Result<(GeneSetHeatmapReport, Vec<SavedHeatmapInput>), String> {
        let request = GeneSetHeatmapRequest {
            reports: sources.iter().map(|s| s.input().clone()).collect(),
            view: GroupHeatmapView::Groups,
            metric,
            scale_max,
            format: HeatmapFormat::Json,
        };
        let mut snapshots = Vec::new();
        let matrix = Self::assemble_heatmap(&request, |index, input, remaining| {
            let saved = match &sources[index] {
                HeatmapSource::File(_) => {
                    let report_json = read_file(Path::new(&input.path), remaining)?;
                    SavedHeatmapInput {
                        input: input.clone(),
                        sha256: sha256_prefixed_bytes(report_json.as_bytes()),
                        report_json,
                    }
                }
                HeatmapSource::Snapshot(saved) => saved.clone(),
            };
            let raw = saved.report_json.clone();
            snapshots.push(saved);
            Ok(raw)
        })
        .map_err(|e| e.message)?;
        for (saved, column) in snapshots.iter().zip(&matrix.columns) {
            if saved.sha256 != column.sha256 {
                return Err(format!("Report checksum mismatch: {}", column.input.label));
            }
        }
        Ok((matrix, snapshots))
    }

    /// Stage a new comparison beside its destination. The caller publishes only a current result.
    pub fn stage_heatmap_comparison(
        path: &Path,
        matrix: &GeneSetHeatmapReport,
        sources: &[HeatmapSource],
        metric: HeatmapMetric,
        scale_max: f64,
    ) -> Result<tempfile::NamedTempFile, String> {
        if sources.len() != matrix.columns.len()
            || !(2..=64).contains(&sources.len())
            || !(1.0..=1000.0).contains(&scale_max)
        {
            return Err("Compare the current columns before saving".into());
        }
        let mut reports = Vec::new();
        for (source, column) in sources.iter().zip(&matrix.columns) {
            let HeatmapSource::Snapshot(saved) = source else {
                return Err("Compare the current files before saving".into());
            };
            if saved.input != column.input
                || saved.sha256 != column.sha256
                || saved.sha256 != sha256_prefixed_bytes(saved.report_json.as_bytes())
            {
                return Err("The comparison inputs changed. Compare again.".into());
            }
            reports.push(saved.clone());
        }
        let mut comparison = HeatmapComparison {
            schema: HEATMAP_COMPARISON_SCHEMA.into(),
            reports,
            metric,
            scale_max,
            manifest_sha256: String::new(),
        };
        comparison.manifest_sha256 = manifest_digest(&comparison)?;
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let mut stage = tempfile::NamedTempFile::new_in(parent).map_err(|e| e.to_string())?;
        {
            use std::io::{BufWriter, Write};
            let mut writer = BufWriter::new(stage.as_file_mut());
            serde_json::to_writer(&mut writer, &comparison).map_err(|e| e.to_string())?;
            writer.flush().map_err(|e| e.to_string())?;
        }
        if stage.as_file().metadata().map_err(|e| e.to_string())?.len() > MAX_FILE_BYTES {
            return Err("Comparison file too large".into());
        }
        Ok(stage)
    }

    /// No source paths inside the comparison are opened, even on a failed checksum.
    pub fn open_heatmap_comparison(
        path: &Path,
    ) -> Result<(GeneSetHeatmapReport, Vec<SavedHeatmapInput>), String> {
        if !path.is_file() {
            return Err("Choose a local comparison file".into());
        }
        let file = std::fs::File::open(path).map_err(|e| e.to_string())?;
        if file.metadata().map_err(|e| e.to_string())?.len() > MAX_FILE_BYTES {
            return Err("Comparison file too large".into());
        }
        let comparison: HeatmapComparison =
            serde_json::from_reader(BufReader::new(file.take(MAX_FILE_BYTES + 1)))
                .map_err(|e| format!("Expected a saved heatmap comparison: {e}"))?;
        if comparison.schema != HEATMAP_COMPARISON_SCHEMA
            || comparison.manifest_sha256 != manifest_digest(&comparison)?
        {
            return Err("Invalid comparison schema or manifest checksum".into());
        }
        let sources = comparison
            .reports
            .into_iter()
            .map(HeatmapSource::Snapshot)
            .collect::<Vec<_>>();
        Self::compare_heatmap_sources(&sources, comparison.metric, Some(comparison.scale_max))
    }
}
