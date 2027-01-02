//! Resolve one measured feature against its exact G6 annotation and loaded genome anchors.
//! A coordinate overlap is not an isoform assignment or an observation of splicing.

use super::{GentleEngine, SequenceGenomeAnchorSummary, collect_location_ranges_usize};
use crate::digest_utils::sha256_prefixed_bytes;
use crate::dna_sequence::DNAsequence;
use gentle_protocol::GeneLocusProbeClass;
pub use gentle_protocol::gene_heatmap::ProbeGeometry;
use gentle_protocol::gene_heatmap::{GeneHeatmapColumn, ProbeCoordinates};
use gentle_protocol::gene_set_groups::{LimmaFeature, LimmaGeneColumn};
use std::collections::BTreeSet;
use std::io::Read;
use std::path::Path;

#[cfg(test)]
#[path = "gene_probe_navigation_tests.rs"]
mod tests;

#[path = "gene_probe_annotation.rs"]
mod annotation;
pub use annotation::LiveProbeAudit;

#[path = "gene_expression_tracks.rs"]
pub mod expression;

const ANNOTATION_LIMIT: u64 = 256 * 1024 * 1024;

/// A single unambiguous row, not a reconstruction from a gene name or gene bounds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ProbeLocation {
    pub feature_id: String,
    pub annotation_sha256: String,
    pub chromosome: String,
    pub strand: Option<String>,
    pub exon_id: Option<String>,
    pub genome_id: Option<String>,
    pub geometry: ProbeGeometry,
}

/// A transient target bound to a particular loaded project and sequence.
#[derive(Clone, Debug)]
pub struct ProbeFocus {
    pub seq_id: String,
    pub description: String,
    pub start: usize,
    pub end_exclusive: usize,
    pub expression: Option<std::sync::Arc<expression::ExpressionTracks>>,
    project: (u64, u64),
    dna_sha256: String,
    exon: Option<(usize, String)>,
}

impl ProbeFocus {
    /// Reject a stale choice before asking the UI to open a DNA window.
    pub fn matches_loaded_sequence(&self, engine: &GentleEngine) -> bool {
        engine
            .state
            .sequences
            .get(&self.seq_id)
            .is_some_and(|dna| self.matches(engine, &self.seq_id, dna))
    }

    /// Check again after window creation, including a delayed DNA load.
    pub fn matches(&self, engine: &GentleEngine, window_id: &str, dna: &DNAsequence) -> bool {
        self.project == (engine.instance_id(), engine.execution_revision())
            && window_id == self.seq_id
            && sha256_prefixed_bytes(dna.forward_bytes()) == self.dna_sha256
            && self.exon.as_ref().is_none_or(|(index, digest)| {
                dna.features().get(*index).is_some_and(|feature| {
                    crate::feature_location::feature_fingerprint_sha256(feature)
                        .is_ok_and(|hash| &hash == digest)
                })
            })
    }
}

fn contig(value: &str) -> &str {
    value.strip_prefix("chr").unwrap_or(value)
}

fn field<'a>(
    header: &csv::StringRecord,
    row: &'a csv::StringRecord,
    names: &[&str],
) -> Result<Option<&'a str>, String> {
    let mut value = None;
    for (key, raw) in header.iter().zip(row.iter()) {
        if !names.contains(&key) || matches!(raw, "" | "NA" | "---") {
            continue;
        }
        let raw = if names.contains(&"chrom") {
            contig(raw)
        } else {
            raw
        };
        if raw.is_empty() || raw.trim() != raw || value.is_some_and(|v| v != raw) {
            return Err(format!("Invalid or conflicting {} fields", names[0]));
        }
        value = Some(raw);
    }
    Ok(value)
}

fn position(raw: Option<&str>, name: &str) -> Result<usize, String> {
    raw.and_then(|s| s.parse().ok())
        .filter(|n| *n > 0)
        .ok_or_else(|| format!("Missing or invalid 1-based {name}"))
}

// Generic location visitors also include remote ranges and alternatives, which
// cannot be used as definite local navigation targets.
pub(super) fn exact_local(location: &gb_io::seq::Location) -> bool {
    use gb_io::seq::Location;
    match location {
        Location::Range((a, before), (b, after)) => *a >= 0 && b > a && !before.0 && !after.0,
        Location::Complement(inner) => exact_local(inner),
        Location::Join(parts) => !parts.is_empty() && parts.iter().all(exact_local),
        _ => false,
    }
}

fn read_annotation_bytes(path: &Path) -> Result<Vec<u8>, String> {
    if !path.is_file() {
        return Err("Choose a local annotation TSV".into());
    }
    let mut bytes = Vec::new();
    std::fs::File::open(path)
        .and_then(|f| f.take(ANNOTATION_LIMIT + 1).read_to_end(&mut bytes))
        .map_err(|e| e.to_string())?;
    if bytes.len() as u64 > ANNOTATION_LIMIT {
        return Err("Annotation exceeds 256 MiB".into());
    }
    Ok(bytes)
}

fn parse_coordinates(
    header: &csv::StringRecord,
    row: &csv::StringRecord,
    feature_id: &str,
) -> Result<ProbeCoordinates, String> {
    let get = |names: &[&str]| field(header, row, names);
    let chromosome = get(&["chrom", "chromosome", "seqname"])?
        .ok_or("No chromosome for this feature")?;
    let left = get(&["junction_start_edge"])?;
    let right = get(&["junction_stop_edge"])?;
    let mut probe_type = "";
    for name in ["probeset_type", "probe_class", "type", "level"] {
        if let Some(value) = get(&[name])? {
            probe_type = value;
            break;
        }
    }
    let (class, _) = GeneLocusProbeClass::classify(
        probe_type,
        feature_id,
        left.is_some() && right.is_some(),
    );
    if left.is_some() != right.is_some() {
        return Err("Both junction_start_edge and junction_stop_edge are required".into());
    }
    let geometry = if class == GeneLocusProbeClass::Juc {
        let a = position(left, "junction_start_edge")?;
        let b = position(right, "junction_stop_edge")?;
        if a == b {
            return Err("Junction edges must differ".into());
        }
        ProbeGeometry::Junction(a, b)
    } else {
        let a = position(get(&["start", "start_1based"])?, "start")?;
        let b = position(get(&["stop", "end", "end_1based"])?, "stop")?;
        if b < a {
            return Err("Reversed feature interval".into());
        }
        ProbeGeometry::Interval(a, b)
    };
    Ok(ProbeCoordinates {
        chromosome: chromosome.into(),
        strand: get(&["strand"])?.map(String::from),
        exon_id: get(&["exon_id", "exon_ids"])?.map(String::from),
        geometry,
    })
}

impl ProbeLocation {
    /// Read only a user-selected file. The report's annotation_path is never dereferenced.
    pub fn read(
        path: &Path,
        column: &GeneHeatmapColumn,
        feature: &LimmaFeature,
    ) -> Result<Self, String> {
        let bytes = read_annotation_bytes(path)?;
        let digest = sha256_prefixed_bytes(&bytes);
        if column.annotation_sha256.as_deref() != Some(digest.as_str()) {
            return Err("Annotation checksum differs from the saved contrast.".into());
        }
        let request = column.limma.as_ref().ok_or("Missing saved contrast")?;
        let gene = feature.gene_id.as_deref().ok_or("Unassigned probe")?;
        let [token] = feature.annotations.as_slice() else {
            return Err("Expected one annotation token for the selected probe".into());
        };
        let gene_column = match request.gene_column {
            LimmaGeneColumn::GeneId => "gene_id",
            LimmaGeneColumn::GeneSymbol => "gene_symbol",
        };
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .quoting(false)
            .from_reader(bytes.as_slice());
        let header = reader.headers().map_err(|e| e.to_string())?.clone();
        if header.iter().collect::<BTreeSet<_>>().len() != header.len() {
            return Err("Duplicate annotation column".into());
        }
        let index = header
            .iter()
            .position(|name| name == "feature_id")
            .ok_or("Annotation lacks feature_id")?;
        let mut found = None;
        for row in reader.records() {
            let row = row.map_err(|e| e.to_string())?;
            if &row[index] != feature.feature_id.as_str() {
                continue;
            }
            let get = |names: &[&str]| field(&header, &row, names);
            if get(&[gene_column])? != Some(token.as_str())
                || get(&["gene_id"])?.is_some_and(|id| id != gene)
            {
                return Err("Probe annotation disagrees with the saved gene mapping".into());
            }
            let coordinates = parse_coordinates(&header, &row, &feature.feature_id)?;
            let declared = get(&["genome_id"])?;
            if let (Some(a), Some(b)) = (declared, request.genome_id.as_deref())
                && a != b
            {
                return Err("Annotation and saved genome IDs differ".into());
            }
            let location = Self {
                feature_id: feature.feature_id.clone(),
                annotation_sha256: digest.clone(),
                chromosome: coordinates.chromosome,
                strand: coordinates.strand,
                exon_id: coordinates.exon_id,
                genome_id: declared.or(request.genome_id.as_deref()).map(String::from),
                geometry: coordinates.geometry,
            };
            if found.as_ref().is_some_and(|previous| previous != &location) {
                return Err("Multiple locations for this probe; no position selected".into());
            }
            found = Some(location);
        }
        found.ok_or_else(|| "No exact feature_id in this annotation".into())
    }

    fn local_segments(
        &self,
        anchor: &SequenceGenomeAnchorSummary,
    ) -> Option<Vec<(usize, usize, String)>> {
        if anchor.anchor_verified != Some(true)
            || !matches!(anchor.strand, Some('+' | '-'))
            || anchor.start_1based == 0
            || anchor.end_1based < anchor.start_1based
            || contig(&anchor.chromosome) != self.chromosome
        {
            return None;
        }
        let local = |pos| {
            GentleEngine::gene_locus_probe_genomic_to_local(anchor, pos)
                .and_then(|position| position.checked_sub(1))
        };
        Some(match self.geometry {
            ProbeGeometry::Interval(start, end) => {
                let (a, b) = (local(start)?, local(end)?);
                vec![(
                    a.min(b),
                    a.max(b) + 1,
                    format!("Feature {}", self.feature_id),
                )]
            }
            ProbeGeometry::Junction(left, right) => {
                let (a, b) = (local(left)?, local(right)?);
                vec![
                    (a, a + 1, format!("Junction edge {left}")),
                    (b, b + 1, format!("Junction edge {right}")),
                ]
            }
        })
    }
}

impl GentleEngine {
    /// Require the declared coordinate system and full containment. Offer *all* overlapping
    /// exon segments, not the first exon and never the outer bounds of a compound join.
    pub fn probe_navigation_targets(
        &self,
        location: &ProbeLocation,
        genome_id: &str,
    ) -> Result<Vec<ProbeFocus>, String> {
        if genome_id.trim().is_empty()
            || location
                .genome_id
                .as_deref()
                .is_some_and(|id| id != genome_id)
        {
            return Err("Declare the matching genome ID for the annotation coordinates".into());
        }
        let mut targets = Vec::new();
        for anchor in self.list_sequence_genome_anchor_summaries() {
            if anchor.genome_id != genome_id {
                continue;
            }
            let Some(segments) = location.local_segments(&anchor) else {
                continue;
            };
            let Some(dna) = self.state.sequences.get(&anchor.seq_id) else {
                continue;
            };
            if dna.is_protein_sequence() || dna.len() != anchor.end_1based - anchor.start_1based + 1
            {
                continue;
            }
            let fingerprint = sha256_prefixed_bytes(dna.forward_bytes());
            let mut add = |start, end_exclusive, description, exon| {
                targets.push(ProbeFocus {
                    expression: None,
                    seq_id: anchor.seq_id.clone(),
                    description,
                    start,
                    end_exclusive,
                    project: (self.instance_id(), self.execution_revision()),
                    dna_sha256: fingerprint.clone(),
                    exon,
                });
            };
            for (start, end, label) in &segments {
                add(*start, *end, label.clone(), None);
            }
            for (i, feature) in dna.features().iter().enumerate() {
                if !feature.kind.eq_ignore_ascii_case("exon") || !exact_local(&feature.location) {
                    continue;
                }
                let mut ranges = Vec::new();
                collect_location_ranges_usize(&feature.location, &mut ranges);
                for (s, e) in ranges {
                    if s >= e || e > dna.len() || !segments.iter().any(|(a, b, _)| s < *b && e > *a)
                    {
                        continue;
                    }
                    let exon = Self::first_nonempty_feature_qualifier(
                        feature,
                        &["exon_id", "ID", "label"],
                    )
                    .unwrap_or_else(|| format!("#{}", i + 1));
                    let transcript = Self::first_nonempty_feature_qualifier(
                        feature,
                        &["transcript_id", "Parent"],
                    )
                    .map_or_else(String::new, |t| format!(" / {t}"));
                    if let Ok(hash) = crate::feature_location::feature_fingerprint_sha256(feature) {
                        add(
                            s,
                            e,
                            format!("Overlapping exon {exon}{transcript}"),
                            Some((i, hash)),
                        );
                    }
                }
            }
        }
        if targets.is_empty() {
            return Err("No verified project DNA anchor covers this feature on the declared genome and chromosome.".into());
        }
        Ok(targets)
    }
}
