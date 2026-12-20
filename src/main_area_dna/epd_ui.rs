//! Window-local EPDnew comparison. Only fresh engine inspections can supply map positions.

use super::*;
use gentle_protocol::promoter_references::*;
use gentle_protocol::tss_workspace::TssInventoryRow;
use std::io::Read;
use std::path::Path;

mod inspector;
#[cfg(test)]
mod tests;
mod tracks;

#[derive(Debug, Clone, PartialEq, Eq)]
struct LocusStamp {
    seq_id: String,
    owner: u64,
    revision: u64,
    generation: u64,
    length: usize,
    circular: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Target {
    Reference(usize),
    Annotation(usize),
}

#[derive(Debug)]
struct Comparison {
    report: Box<PromoterReferenceReport>,
    references: Vec<(usize, Target)>,
    annotations: Vec<(usize, Target)>,
    by_id: std::collections::BTreeMap<String, usize>,
}

impl Comparison {
    fn new(report: Box<PromoterReferenceReport>, length: usize) -> Result<Self, String> {
        let mut references = Vec::new();
        let mut annotations = Vec::new();
        let mut by_id = std::collections::BTreeMap::new();
        if let Some(PromoterLocusComparison::Evaluated {
            inventory, rows, ..
        }) = &report.locus_comparison
        {
            if !report.query_files_verified || report.hits.len() != rows.len() {
                return Err("Missing EPD verification or comparison rows".into());
            }
            for (index, row) in inventory.rows.iter().enumerate() {
                if row.tss_local_0based >= length
                    || by_id.insert(row.tss_id.clone(), index).is_some()
                {
                    return Err("Invalid or duplicate annotated start".into());
                }
                annotations.push((row.tss_local_0based, Target::Annotation(index)));
            }
            for (index, row) in rows.iter().enumerate() {
                if row.promoter_id != report.hits[index].promoter_id
                    || row
                        .offsets
                        .iter()
                        .any(|offset| !by_id.contains_key(&offset.tss_id))
                {
                    return Err("EPD comparison does not match the inventory".into());
                }
                if let Some(at) = row.tss_local_0based {
                    if at >= length {
                        return Err("EPD start is outside the displayed DNA".into());
                    }
                    references.push((at, Target::Reference(index)));
                }
            }
            references.sort_by_key(|marker| marker.0);
            annotations.sort_by_key(|marker| marker.0);
        }
        Ok(Self {
            report,
            references,
            annotations,
            by_id,
        })
    }

    fn row(&self, index: usize) -> Option<&PromoterLocusRow> {
        match self.report.locus_comparison.as_ref()? {
            PromoterLocusComparison::Evaluated { rows, .. } => rows.get(index),
            _ => None,
        }
    }

    fn annotation(&self, index: usize) -> Option<&TssInventoryRow> {
        match self.report.locus_comparison.as_ref()? {
            PromoterLocusComparison::Evaluated { inventory, .. } => inventory.rows.get(index),
            _ => None,
        }
    }

    fn position(&self, target: Target) -> Option<usize> {
        match target {
            Target::Reference(i) => self.row(i)?.tss_local_0based,
            Target::Annotation(i) => Some(self.annotation(i)?.tss_local_0based),
        }
    }
}

enum Job {
    Load(std::path::PathBuf),
    Compare(Box<PromoterReferenceRequest>),
}

#[derive(Debug)]
enum Outcome {
    Draft(Box<PromoterReferenceRequest>),
    Compared(Arc<Comparison>),
}

fn load_request(path: &Path, seq_id: &str) -> Result<Box<PromoterReferenceRequest>, String> {
    const LIMIT: u64 = 1024 * 1024;
    let mut bytes = Vec::new();
    std::fs::File::open(path)
        .and_then(|file| file.take(LIMIT + 1).read_to_end(&mut bytes))
        .map_err(|e| format!("Cannot read request: {e}"))?;
    if bytes.len() as u64 > LIMIT {
        return Err("Select a promoter request JSON (maximum 1 MiB), not a data file".into());
    }
    let mut request: Box<PromoterReferenceRequest> =
        serde_json::from_slice(&bytes).map_err(|e| {
            format!("Expected a promoters reference-inspect request, not a result: {e}")
        })?;
    let locus = request.locus.get_or_insert_with(|| PromoterLocusRequest {
        seq_id: seq_id.into(),
        gene_query: String::new(),
        prepared_manifest_path: String::new(),
    });
    if locus.seq_id != seq_id {
        return Err(format!("Request is for '{}', not '{seq_id}'", locus.seq_id));
    }
    Ok(request)
}

fn inspect(
    engine: &Arc<RwLock<GentleEngine>>,
    dna: &Arc<RwLock<DNAsequence>>,
    stamp: &LocusStamp,
    request: Box<PromoterReferenceRequest>,
) -> Result<Arc<Comparison>, String> {
    if request
        .locus
        .as_ref()
        .is_none_or(|locus| locus.seq_id != stamp.seq_id)
    {
        return Err("Select a request for this project sequence".into());
    }
    let report = crate::background_engine::execute_read_only_operation_on_engine_snapshot(
        engine,
        Operation::InspectPromoterReferences { request },
    )
    .map_err(|e| e.message)?
    .promoter_references
    .ok_or("Missing EPD inspection result")?;
    if let Some(PromoterLocusComparison::Evaluated { inventory, .. }) = &report.locus_comparison {
        // The sequence window can still hold an older copy of the same sequence ID.
        let anchor = engine
            .read()
            .map_err(|_| "Cannot read project")?
            .sequence_genome_anchor_summary(&stamp.seq_id)
            .map_err(|e| e.message)?;
        let displayed = dna.read().map_err(|_| "Cannot read displayed DNA")?;
        if !GentleEngine::tss_inventory_matches_display(&displayed, &anchor, inventory)
            .map_err(|e| e.message)?
        {
            return Err("Displayed locus differs from the inventory. Reopen the sequence and compare again.".into());
        }
    }
    Comparison::new(report, stamp.length).map(Arc::new)
}

type EpdReceiver = Arc<Mutex<Receiver<Result<Outcome, String>>>>;

#[derive(Clone, Debug, Default)]
pub(super) struct EpdUi {
    pub(super) active_tab: bool,
    draft: Option<Box<PromoterReferenceRequest>>,
    stamp: Option<LocusStamp>,
    pending: Option<EpdReceiver>,
    comparison: Option<Arc<Comparison>>,
    selected: Option<Target>,
    cluster: Vec<Target>,
    hide_tracks: bool,
    message: String,
}

impl EpdUi {
    fn invalidate(&mut self, message: &str) {
        self.pending = None;
        self.stamp = None;
        self.comparison = None;
        self.selected = None;
        self.cluster.clear();
        self.message = message.into();
    }
}

impl MainAreaDna {
    fn epd_stamp(&self) -> Option<LocusStamp> {
        let engine = self.engine.as_ref()?.try_read().ok()?;
        let dna = self.dna.try_read().ok()?;
        Some(LocusStamp {
            seq_id: self.seq_id.clone()?,
            owner: engine.instance_id(),
            revision: engine.structural_revision(),
            generation: dna.feature_generation(),
            length: dna.len(),
            circular: dna.is_circular(),
        })
    }

    fn current_epd(&self) -> Option<Arc<Comparison>> {
        let result = self.epd_ui.comparison.as_ref()?;
        (self.epd_ui.stamp.as_ref()? == &self.epd_stamp()?).then(|| result.clone())
    }

    fn start_epd(&mut self, job: Job, ctx: &egui::Context) {
        if self.epd_ui.pending.is_some() {
            return;
        }
        let (Some(stamp), Some(engine)) = (self.epd_stamp(), self.engine.clone()) else {
            self.epd_ui.message = "Project unavailable or busy. Retry on a loaded locus.".into();
            return;
        };
        let dna = self.dna.clone();
        if matches!(job, Job::Load(_)) {
            self.epd_ui.draft = None;
            self.epd_ui.invalidate("Reading local request...");
        } else {
            self.epd_ui
                .invalidate("Checking EPD files, locus and annotated starts...");
        }
        let (tx, rx) = mpsc::channel();
        let context = ctx.clone();
        self.epd_ui.stamp = Some(stamp.clone());
        let worker = std::thread::Builder::new()
            .name("epd-locus-inspection".into())
            .stack_size(16 * 1024 * 1024)
            .spawn(move || {
                let outcome = match job {
                    Job::Load(path) => load_request(&path, &stamp.seq_id).map(Outcome::Draft),
                    Job::Compare(request) => {
                        inspect(&engine, &dna, &stamp, request).map(Outcome::Compared)
                    }
                };
                let _ = tx.send(outcome);
                context.request_repaint();
            });
        match worker {
            Ok(_) => self.epd_ui.pending = Some(Arc::new(Mutex::new(rx))),
            Err(error) => self
                .epd_ui
                .invalidate(&format!("Cannot start EPD worker: {error}")),
        }
    }

    pub(super) fn poll_epd(&mut self, ctx: &egui::Context) {
        let Some(expected) = &self.epd_ui.stamp else {
            return;
        };
        let Some(current) = self.epd_stamp() else {
            ctx.request_repaint_after(Duration::from_millis(100));
            return;
        };
        if expected != &current {
            self.epd_ui
                .invalidate("Project or locus changed. Compare again.");
            return;
        }
        let Some(rx) = &self.epd_ui.pending else {
            return;
        };
        let result = match rx.lock().map(|receiver| receiver.try_recv()) {
            Ok(Ok(result)) => result,
            Ok(Err(mpsc::TryRecvError::Empty)) => {
                ctx.request_repaint_after(Duration::from_millis(100));
                return;
            }
            _ => Err("EPD worker disconnected".into()),
        };
        self.epd_ui.pending = None;
        match result {
            Ok(Outcome::Draft(request)) => {
                self.epd_ui.draft = Some(request);
                self.epd_ui
                    .invalidate("Check paths and both selectors before comparing.");
            }
            Ok(Outcome::Compared(result)) => {
                self.epd_ui.message.clear();
                self.epd_ui.comparison = Some(result);
                self.epd_ui.hide_tracks = false;
            }
            Err(error) => self.epd_ui.invalidate(&error),
        }
        ctx.request_repaint();
    }

    fn focus_epd(&mut self, target: Target) -> bool {
        let Some(at) = self
            .current_epd()
            .and_then(|result| result.position(target))
        else {
            self.epd_ui.message = "No current verified position. Check the comparison.".into();
            return false;
        };
        let (_, span, _) = self.current_linear_viewport();
        if let Err(error) = self.set_selection_range_0based(at, at + 1) {
            self.epd_ui.message = error;
            return false;
        }
        self.map_dna.select_feature(None);
        self.sync_selection_formula_text_to_range(at, at + 1);
        let span = span.min(500);
        self.set_linear_viewport_in_view(at.saturating_sub(span / 2), span, false);
        self.sync_linear_view_input_fields_to_viewport();
        self.epd_ui.selected = Some(target);
        self.epd_ui.cluster.clear();
        self.epd_ui.hide_tracks = false;
        self.show_map = true;
        self.show_sequence = true;
        self.primary_map_mode = PrimaryMapMode::Standard;
        true
    }
}
