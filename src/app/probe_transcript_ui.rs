//! G18: inspect a live, verified G17 matrix without reopening paths embedded in reports.

use super::{Arc, GentleEngine, HeatmapFormat, HeatmapView, Outcome, Output, RwLock, Ui, egui};
use crate::engine::gene_probe_navigation::{
    LiveProbeAudit, ProbeFocus, expression::ExpressionTracks,
};
use gentle_protocol::gene_expression_map::ExpressionMapProbe;
use gentle_protocol::gene_heatmap::{GeneHeatmapReport, ProbeGeometry};
use gentle_protocol::probe_transcripts::{ProbeModelScope, ProbeTranscriptMatrixReport};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::PathBuf;

#[path = "probe_transcript_grid.rs"]
mod grid;
#[cfg(test)]
#[path = "probe_transcript_ui_tests.rs"]
mod tests;

pub(super) enum Source {
    Heatmap {
        target: ProbeFocus,
        audit: Arc<LiveProbeAudit>,
        columns: BTreeSet<usize>,
    },
    Map(Arc<ExpressionTracks>, f64),
}

impl Source {
    fn open(
        self,
        engine: &RwLock<GentleEngine>,
        source: &Arc<GeneHeatmapReport>,
    ) -> Result<TranscriptView, String> {
        let (tracks, scale) = match self {
            Self::Heatmap {
                target,
                audit,
                columns,
            } => {
                audit.recheck_sources()?;
                let guard = engine.read().map_err(|_| "Cannot read project")?;
                if !target.matches_loaded_sequence(&guard) {
                    return Err("DNA target changed. Find the probe again.".into());
                }
                let tracks =
                    audit.project_window(&guard, &target.seq_id, source, &columns, None)?;
                (Arc::new(tracks), source.scale_max)
            }
            Self::Map(tracks, scale) => {
                if !tracks.source.ptr_eq(&Arc::downgrade(source)) {
                    return Err(
                        "The original heatmap is no longer active. Locate the probe again.".into(),
                    );
                }
                tracks.audit.recheck_sources()?;
                (tracks, scale)
            }
        };
        // Copy just this locus. Exon matching, feature fingerprinting and file I/O
        // must not keep the live project locked.
        let dna = {
            let guard = engine.read().map_err(|_| "Cannot read project")?;
            if !tracks.current(&guard, &tracks.seq_id) {
                return Err("The expression map is stale. Locate the probe again.".into());
            }
            guard
                .state()
                .sequences
                .get(&tracks.seq_id)
                .ok_or("DNA not loaded")?
                .clone()
        };
        let report = GentleEngine::live_probe_transcript_matrix(&dna, source, &tracks, scale)
            .map_err(|e| e.message)?;
        let data = MatrixData::new(report, tracks, dna.feature_generation());
        Ok(TranscriptView::new(data))
    }
}

struct MatrixData {
    report: ProbeTranscriptMatrixReport,
    tracks: Arc<ExpressionTracks>,
    generation: u64,
    positions: Vec<Option<ProbeGeometry>>,
    // Source lanes can omit different probes. Never align them by row number.
    probes: Vec<Vec<Option<usize>>>,
}

impl MatrixData {
    fn new(
        report: ProbeTranscriptMatrixReport,
        tracks: Arc<ExpressionTracks>,
        generation: u64,
    ) -> Self {
        let probes = report
            .source
            .lanes
            .iter()
            .map(|lane| {
                let by_id: BTreeMap<_, _> = lane
                    .probes
                    .iter()
                    .enumerate()
                    .map(|(i, p)| (p.feature_id.as_str(), i))
                    .collect();
                report
                    .rows
                    .iter()
                    .map(|r| by_id.get(r.feature_id.as_str()).copied())
                    .collect()
            })
            .collect();
        let locations = GentleEngine::probe_transcript_locations(&report.source);
        let positions = report
            .rows
            .iter()
            .map(|r| locations[r.feature_id.as_str()])
            .collect();
        Self {
            report,
            tracks,
            generation,
            probes,
            positions,
        }
    }

    fn measurement(&self, row: usize, lane: usize) -> Option<&ExpressionMapProbe> {
        let index = self.probes[lane][row]?;
        self.report.source.lanes[lane].probes.get(index)
    }

    fn geometry(&self, row: usize) -> Option<ProbeGeometry> {
        self.positions[row]
    }

    fn current(&self, engine: &GentleEngine) -> bool {
        let id = &self.report.source.seq_id;
        self.tracks.current(engine, id)
            && engine
                .state()
                .sequences
                .get(id)
                .is_some_and(|dna| dna.feature_generation() == self.generation)
    }

    fn navigate(&self, engine: &RwLock<GentleEngine>, row: usize, second: bool) -> Outcome {
        self.tracks.audit.recheck_sources()?;
        let guard = engine.read().map_err(|_| "Cannot read project")?;
        if !self.current(&guard) || self.geometry(row).is_none() {
            return Err("No current, confirmed location. Check assignments again.".into());
        }
        let target = self
            .tracks
            .probe_focus(&guard, &self.report.rows[row].feature_id, second)?;
        Ok(Output::ProbeFocus(target))
    }

    fn stage(
        &self,
        engine: &RwLock<GentleEngine>,
        format: HeatmapFormat,
        path: PathBuf,
    ) -> Outcome {
        let text = GentleEngine::probe_transcript_export(&self.report, format)?;
        let mut file =
            tempfile::NamedTempFile::new_in(path.parent().ok_or("Missing destination directory")?)
                .map_err(|e| e.to_string())?;
        file.write_all(text.as_bytes()).map_err(|e| e.to_string())?;
        self.tracks.audit.recheck_sources()?;
        let guard = engine.read().map_err(|_| "Cannot read project")?;
        if !self.current(&guard) {
            return Err("DNA or features changed. Reopen the matrix.".into());
        }
        Ok(Output::Staged(file, path))
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Column {
    Model(usize),
    Lane(usize),
}

enum Action {
    Back,
    Export(HeatmapFormat),
    Location(usize, bool),
    Measurement(usize, usize),
}

pub(super) struct TranscriptView {
    data: Arc<MatrixData>,
    search: String,
    distinguishing: bool,
    visible: Vec<usize>,
    selected: Option<(usize, Column)>,
}

impl TranscriptView {
    fn new(data: MatrixData) -> Self {
        Self {
            visible: (0..data.report.rows.len()).collect(),
            data: Arc::new(data),
            search: String::new(),
            distinguishing: false,
            selected: None,
        }
    }

    fn filter(&mut self) {
        let query = self.search.trim().to_lowercase();
        self.visible = self
            .data
            .report
            .rows
            .iter()
            .enumerate()
            .filter(|(_, r)| !self.distinguishing || r.scope == ProbeModelScope::OneOfMany)
            .filter(|(_, r)| query.is_empty() || r.feature_id.to_lowercase().contains(&query))
            .map(|(i, _)| i)
            .collect();
        if self
            .selected
            .is_some_and(|(i, _)| !self.visible.contains(&i))
        {
            self.selected = None;
        }
    }

    fn select(&mut self, row: usize, column: Column) -> Option<Action> {
        self.selected = Some((row, column));
        match column {
            Column::Model(_) => self
                .data
                .geometry(row)
                .map(|_| Action::Location(row, false)),
            Column::Lane(i) => self
                .data
                .measurement(row, i)
                .map(|_| Action::Measurement(row, i)),
        }
    }
}

impl HeatmapView {
    pub(in crate::app::gene_set_ui) fn compare_track_transcripts(
        &mut self,
        engine: &Arc<RwLock<GentleEngine>>,
        tracks: Arc<ExpressionTracks>,
        scale: f64,
    ) {
        self.open_transcripts(engine, Source::Map(tracks, scale));
    }

    pub(super) fn open_transcripts(&mut self, engine: &Arc<RwLock<GentleEngine>>, source: Source) {
        if self.pending.is_some() {
            self.status = "Heatmap busy. Wait for completion or stop waiting.".into();
            return;
        }
        let Some(report) = self.genes.as_mut().and_then(|view| view.matrix_source()) else {
            self.status =
                "The original heatmap is no longer active or has unapplied settings.".into();
            return;
        };
        let engine = engine.clone();
        self.transcripts = None;
        self.start("Checking probes and transcript models...", move || {
            source
                .open(&engine, &report)
                .map(|matrix| Output::Transcripts(Box::new(matrix)))
        });
        self.transcript_work = self.pending.is_some();
    }

    pub(in crate::app::gene_set_ui) fn stop_transcript_work(&mut self) {
        if self.transcript_work {
            self.stop_waiting();
        }
    }

    fn follow_measurement(&mut self, row: usize, lane: usize) {
        let Some(view) = &self.transcripts else {
            return;
        };
        let data = &view.data;
        let Some(probe) = data.measurement(row, lane) else {
            return;
        };
        let column = data.tracks.lanes[lane].column;
        if self
            .genes
            .as_mut()
            .is_some_and(|gene| gene.select_feature(&data.tracks, column, &probe.feature_id))
        {
            self.transcripts = None;
            self.status.clear();
        } else {
            self.status = "Cannot find this measurement in the source heatmap.".into();
        }
    }

    pub(super) fn render_transcripts(&mut self, ui: &mut Ui, engine: &Arc<RwLock<GentleEngine>>) {
        let Some(view) = self.transcripts.as_mut() else {
            return;
        };
        let Some(action) = view.show(ui) else { return };
        let data = view.data.clone();
        let engine = engine.clone();
        match action {
            Action::Back => {
                self.transcripts = None;
                self.status.clear();
            }
            Action::Measurement(row, lane) => self.follow_measurement(row, lane),
            Action::Location(row, second) => {
                self.start("Checking location...", move || {
                    data.navigate(&engine, row, second)
                });
            }
            Action::Export(format) => {
                let ext = match format {
                    HeatmapFormat::Json => "json",
                    HeatmapFormat::Svg => "svg",
                    HeatmapFormat::Tsv => "tsv",
                };
                if let Some(path) = rfd::FileDialog::new()
                    .set_file_name(format!("probe-transcripts.{ext}"))
                    .add_filter(ext, &[ext])
                    .save_file()
                {
                    self.start("Preparing full matrix export...", move || {
                        data.stage(&engine, format, path)
                    });
                }
            }
        }
        self.transcript_work = self.pending.is_some();
        ui.ctx().request_repaint();
    }
}
