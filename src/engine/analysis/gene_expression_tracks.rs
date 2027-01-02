//! G15: read-only projection of saved G8 measurements through one live G13 mapping.
//! Local coordinates are 0-based half-open. Junctions have two distinct bases, not a span.

use super::{
    GentleEngine, LiveProbeAudit, ProbeFocus, ProbeGeometry, SequenceGenomeAnchorSummary, contig,
};
use gentle_protocol::gene_expression_map::ProbePlacement;
use gentle_protocol::gene_heatmap::{GeneHeatmapReport, ProbeAnnotationStatus};
use gentle_protocol::gene_set_groups::LimmaFeatureStatus;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};
use std::sync::{Arc, Weak};

/// A window-local snapshot, never a DNA feature or an input to a statistical test.
#[derive(Debug)]
pub struct ExpressionTracks {
    pub seq_id: String,
    pub gene: String,
    pub genome: String,
    pub scale: f64,
    pub lanes: Vec<ExpressionLane>,
    pub audit: Arc<LiveProbeAudit>,
    pub source: Weak<GeneHeatmapReport>,
    project: (u64, u64),
    pub(crate) anchor: SequenceGenomeAnchorSummary,
    pub(crate) dna_sha256: String,
}

#[derive(Debug)]
pub struct ExpressionLane {
    pub column: usize,
    pub label: String,
    pub contrast: String,
    pub contrast_sha256: String,
    pub report_sha256: String,
    pub marks: Vec<ExpressionMark>,
    pub omitted: usize,
    pub(crate) omissions: BTreeMap<String, ProbePlacement>,
}

impl ExpressionLane {
    pub fn caption(&self) -> String {
        format!(
            "{} / {} | {} mapped, {} omitted",
            self.label,
            self.contrast,
            self.marks.len(),
            self.omitted
        )
    }
}

#[derive(Debug)]
pub struct ExpressionMark {
    pub feature_id: String,
    pub local: LocalMark,
    pub genomic: String,
    pub log_fc: Option<f64>,
    pub adj_p: Option<f64>,
    pub call: LimmaFeatureStatus,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LocalMark {
    Interval(usize, usize),
    Junction(usize, usize),
}

impl LocalMark {
    pub(crate) fn placement(self, start: usize, end: usize) -> ProbePlacement {
        use ProbePlacement::*;
        match self {
            Self::Interval(a, b) if b <= start || a >= end => OutsideView,
            Self::Interval(a, b) if a < start || b > end => ClippedInterval,
            Self::Interval(..) => Visible,
            Self::Junction(a, b) => match ((start..end).contains(&a), (start..end).contains(&b)) {
                (true, true) => Visible,
                (true, false) => FirstEdgeOnly,
                (false, true) => SecondEdgeOnly,
                (false, false) => OutsideView,
            },
        }
    }

    pub(crate) fn one_based(self) -> ProbeGeometry {
        match self {
            Self::Interval(a, b) => ProbeGeometry::Interval(a + 1, b),
            Self::Junction(a, b) => ProbeGeometry::Junction(a + 1, b + 1),
        }
    }
}

impl ExpressionMark {
    /// Match the G8 tile convention: a partial measurement is not a measured zero.
    pub fn color(&self, scale: f64) -> Option<[u8; 3]> {
        self.adj_p?;
        Some(GentleEngine::gene_heatmap_color(self.log_fc? / scale))
    }

    pub fn detail(&self) -> String {
        let number = |x: Option<f64>| x.map_or_else(|| "NA".into(), |v| v.to_string());
        format!(
            "{} | {} | {:?} | logFC {} | adjusted p {}",
            self.feature_id,
            self.genomic,
            self.call,
            number(self.log_fc),
            number(self.adj_p)
        )
    }
}

impl LiveProbeAudit {
    /// Share a coordinate check only across columns with the identical G6 key and file.
    pub fn track_column<'a>(
        &self,
        report: &'a GeneHeatmapReport,
        col: usize,
    ) -> Result<(&'a str, &'a str), String> {
        let audit = self.report();
        let column = report.columns.get(col).ok_or("Unknown contrast column")?;
        let source = column.limma.as_ref().ok_or("No limma measurements")?;
        if report.group != audit.group
            || column.annotation_sha256.as_ref() != Some(&audit.original_sha256)
            || source.gene_column != audit.gene_column
        {
            return Err("Different mapping or gene column".into());
        }
        if source
            .genome_id
            .as_ref()
            .is_some_and(|id| id != &audit.request.genome_id)
        {
            return Err("Different reference genome".into());
        }
        let digest = column
            .contrast_sha256
            .as_deref()
            .ok_or("Missing contrast digest")?;
        Ok((&source.contrast, digest))
    }

    /// Called in the G14 worker after checking both files outside the engine lock.
    pub fn project_expression(
        self: &Arc<Self>,
        engine: &GentleEngine,
        target: &ProbeFocus,
        report: &Arc<GeneHeatmapReport>,
        columns: &BTreeSet<usize>,
    ) -> Result<ExpressionTracks, String> {
        if !target.matches_loaded_sequence(engine) {
            return Err("DNA target changed. Find the probe again.".into());
        }
        let tracks = self.project_window(
            engine,
            &target.seq_id,
            report,
            columns,
            Some(&target.dna_sha256),
        )?;
        if tracks.lanes.iter().all(|l| l.marks.is_empty()) {
            return Err("No corroborated probes in this window for the selected columns".into());
        }
        Ok(tracks)
    }

    /// CLI/MCP name the window directly. Only the GUI has an already checked
    /// focus digest. Preserve non-mappable rows for the tabular audit.
    pub(crate) fn project_window(
        self: &Arc<Self>,
        engine: &GentleEngine,
        seq_id: &str,
        report: &Arc<GeneHeatmapReport>,
        columns: &BTreeSet<usize>,
        checked_digest: Option<&str>,
    ) -> Result<ExpressionTracks, String> {
        let audit = self.report();
        let input = &audit.request;
        if columns.is_empty() {
            return Err("Select at least one contrast column".into());
        }
        let dna = engine.state.sequences.get(seq_id).ok_or("DNA not loaded")?;
        if dna.is_circular() || dna.is_protein_sequence() {
            return Err("Expression tracks require linear DNA".into());
        }
        let original = report
            .columns
            .iter()
            .position(|c| c.input.label == input.column)
            .ok_or("Checked column no longer present")?;
        self.track_column(report, original)?;
        let checked = &report.columns[original];
        if checked.sha256 != audit.report_sha256
            || checked.contrast_sha256.as_ref() != Some(&audit.contrast_sha256)
        {
            return Err("Checked contrast changed".into());
        }
        let row = report
            .rows
            .iter()
            .find(|r| r.gene_id == input.gene_id)
            .ok_or("Unknown gene")?;
        let anchor = engine
            .sequence_genome_anchor_summary(seq_id)
            .map_err(|e| e.message)?;
        if anchor.genome_id != input.genome_id
            || anchor.anchor_verified != Some(true)
            || !matches!(anchor.strand, Some('+' | '-'))
            || anchor.start_1based == 0
            || contig(&anchor.chromosome).is_empty()
            || anchor
                .end_1based
                .checked_sub(anchor.start_1based)
                .and_then(|n| n.checked_add(1))
                != Some(dna.len())
        {
            return Err("Ambiguous, incompatible or unverified genome anchor".into());
        }

        let mut lanes = Vec::new();
        for &col in columns {
            let (contrast, contrast_digest) = self.track_column(report, col)?;
            let column = &report.columns[col];
            let cell = row.cells.get(col).ok_or("Missing gene cell")?;
            let mut marks = Vec::new();
            let mut omissions = BTreeMap::new();
            for f in &cell.features {
                let Ok(index) = audit
                    .rows
                    .binary_search_by(|p| p.feature_id.cmp(&f.feature_id))
                else {
                    omissions.insert(f.feature_id.clone(), ProbePlacement::NotAudited);
                    continue;
                };
                let proof = &audit.rows[index];
                if proof.status != ProbeAnnotationStatus::Matched {
                    omissions.insert(f.feature_id.clone(), ProbePlacement::NotCorroborated);
                    continue;
                }
                if f.gene_id.as_ref() != Some(&row.gene_id)
                    || !matches!(f.annotations.as_slice(), [t] if t == &proof.original_token)
                {
                    omissions.insert(f.feature_id.clone(), ProbePlacement::AssignmentMismatch);
                    continue;
                }
                let location = self.matched_location(&f.feature_id)?;
                let Some(parts) = location.local_segments(&anchor) else {
                    let reason = if contig(&anchor.chromosome) != location.chromosome {
                        ProbePlacement::OtherContig
                    } else {
                        ProbePlacement::OutsideSequence
                    };
                    omissions.insert(f.feature_id.clone(), reason);
                    continue;
                };
                let (local, positions) = match location.geometry {
                    ProbeGeometry::Interval(a, b) => (
                        LocalMark::Interval(parts[0].0, parts[0].1),
                        format!("{a}..{b}"),
                    ),
                    ProbeGeometry::Junction(a, b) => (
                        LocalMark::Junction(parts[0].0, parts[1].0),
                        format!("edges {a}, {b}"),
                    ),
                };
                marks.push(ExpressionMark {
                    feature_id: f.feature_id.clone(),
                    local,
                    genomic: format!(
                        "{}:{} ({})",
                        location.chromosome,
                        positions,
                        location.strand.as_deref().unwrap_or("?")
                    ),
                    log_fc: f.log_fc,
                    adj_p: f.adj_p,
                    call: f.status,
                });
            }
            lanes.push(ExpressionLane {
                column: col,
                label: column.input.label.clone(),
                contrast: contrast.into(),
                contrast_sha256: contrast_digest.into(),
                report_sha256: column.sha256.clone(),
                omitted: omissions.len(),
                omissions,
                marks,
            });
        }
        Ok(ExpressionTracks {
            seq_id: seq_id.to_owned(),
            gene: row.gene_id.clone(),
            genome: input.genome_id.clone(),
            scale: report.scale_max,
            lanes,
            audit: self.clone(),
            source: Arc::downgrade(report),
            project: (engine.instance_id(), engine.structural_revision()),
            anchor,
            dna_sha256: checked_digest.map_or_else(
                || crate::digest_utils::sha256_prefixed_bytes(dna.forward_bytes()),
                str::to_owned,
            ),
        })
    }
}

/// Clipped pixel geometry shared by the interactive map and SVG. Edge markers
/// are kept in source order even on reverse-strand windows.
#[derive(Debug)]
pub struct Glyph {
    pub mark: usize,
    pub x: (f32, f32),
    pub edges: [Option<f32>; 2],
}

#[derive(Debug)]
pub struct Band {
    pub lane: usize,
    pub first: bool,
    pub glyphs: Vec<Glyph>,
}

impl ExpressionTracks {
    pub fn current(&self, engine: &GentleEngine, seq_id: &str) -> bool {
        self.seq_id == seq_id
            && self.project == (engine.instance_id(), engine.structural_revision())
    }

    pub fn matches_bases(&self, bases: &[u8]) -> bool {
        crate::digest_utils::sha256_prefixed_bytes(bases) == self.dna_sha256
    }

    /// Resolve only a mark actually projected onto this window. A junction
    /// selects one base in source order, never the intervening intron.
    #[cfg(feature = "desktop-gui")]
    pub(crate) fn probe_focus(
        self: &Arc<Self>,
        engine: &GentleEngine,
        feature_id: &str,
        second_edge: bool,
    ) -> Result<ProbeFocus, String> {
        if !self.current(engine, &self.seq_id) {
            return Err("DNA target changed. Locate the probe again.".into());
        }
        let mut positions = self
            .lanes
            .iter()
            .flat_map(|lane| &lane.marks)
            .filter(|m| m.feature_id == feature_id)
            .map(|m| m.local);
        let mark = positions.next().ok_or("No checked location on this DNA")?;
        if positions.any(|position| position != mark) {
            return Err("Inconsistent locations for this probe".into());
        }
        let (start, end_exclusive, label) = match mark {
            LocalMark::Interval(a, b) if !second_edge => (a, b, "interval"),
            LocalMark::Interval(..) => return Err("This probe is not a junction".into()),
            LocalMark::Junction(_, b) if second_edge => (b, b + 1, "edge 2"),
            LocalMark::Junction(a, _) => (a, a + 1, "edge 1"),
        };
        Ok(ProbeFocus {
            seq_id: self.seq_id.clone(),
            description: format!("{} / {feature_id} / {label}", self.gene),
            start,
            end_exclusive,
            expression: Some(self.clone()),
            project: (engine.instance_id(), engine.execution_revision()),
            dna_sha256: self.dna_sha256.clone(),
            exon: None,
        })
    }

    pub fn tooltip(&self, lane: &ExpressionLane, mark: &ExpressionMark) -> String {
        let audit = self.audit.report();
        format!(
            "{} / {} / {}\n{}\n{} | {} | matched\nContrast: {}\nReport: {}\nMapping: {}\nCoordinates: {}",
            self.gene,
            lane.label,
            lane.contrast,
            mark.detail(),
            self.genome,
            self.seq_id,
            lane.contrast_sha256,
            lane.report_sha256,
            audit.original_sha256,
            audit.coordinates_sha256
        )
    }

    /// Pack overlapping features without averaging values or hiding coincident probes.
    pub fn layout(&self, start: usize, span: usize, width: f32) -> Vec<Band> {
        let mut bands = Vec::new();
        if span == 0 || !width.is_finite() || width <= 0.0 {
            return bands;
        }
        let end = start.saturating_add(span);
        let x = |p: usize| (p - start) as f32 / span as f32 * width;
        let edge = |p: usize| (start..end).contains(&p).then(|| (x(p) + x(p + 1)) * 0.5);
        for (i, lane) in self.lanes.iter().enumerate() {
            let mut glyphs = Vec::new();
            for (j, mark) in lane.marks.iter().enumerate() {
                if mark.local.placement(start, end) == ProbePlacement::OutsideView {
                    continue;
                }
                let (l, r, edges) = match mark.local {
                    LocalMark::Interval(a, b) => {
                        let l = x(a.max(start));
                        let r = x(b.min(end)).max(l + 4.0).min(width);
                        (l.min((r - 4.0).max(0.0)), r, [None; 2])
                    }
                    LocalMark::Junction(a, b) => {
                        let edges = [edge(a), edge(b)];
                        let (l, r) = match edges {
                            [Some(a), Some(b)] => (a.min(b), a.max(b)),
                            [Some(a), None] | [None, Some(a)] => (a, a),
                            _ => continue,
                        };
                        ((l - 4.0).max(0.0), (r + 4.0).min(width), edges)
                    }
                };
                glyphs.push(Glyph {
                    mark: j,
                    x: (l, r),
                    edges,
                });
            }
            glyphs.sort_by(|a, b| a.x.0.total_cmp(&b.x.0));
            let base = bands.len();
            let mut ends = BinaryHeap::<Reverse<(usize, usize)>>::new();
            bands.push(Band {
                lane: i,
                first: true,
                glyphs: Vec::new(),
            });
            for glyph in glyphs {
                let index = if let Some(&Reverse((right, index))) = ends.peek()
                    && right <= glyph.x.0 as usize
                {
                    ends.pop();
                    index
                } else if ends.is_empty() {
                    base
                } else {
                    bands.push(Band {
                        lane: i,
                        first: false,
                        glyphs: Vec::new(),
                    });
                    bands.len() - 1
                };
                ends.push(Reverse(((glyph.x.1 + 3.0).ceil() as usize, index)));
                bands[index].glyphs.push(glyph);
            }
        }
        bands
    }
}
