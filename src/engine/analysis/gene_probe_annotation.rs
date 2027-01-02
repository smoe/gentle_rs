//! G13 checks a second local position table against the original G6 assignments.
//! G14 permits navigation only from a live audit, never from a serialized report.

use super::{
    ANNOTATION_LIMIT, GentleEngine, LimmaFeature, LimmaGeneColumn, ProbeGeometry, ProbeLocation,
    field, parse_coordinates, position, read_annotation_bytes, sha256_prefixed_bytes,
};
use crate::digest_utils::sha256_file_hex;
use csv::StringRecord;
use gentle_protocol::GeneLocusProbeClass;
use gentle_protocol::gene_heatmap::{
    GeneHeatmapReport, PROBE_ANNOTATION_SCHEMA, ProbeAnnotationAudit, ProbeAnnotationRequest,
    ProbeAnnotationRow, ProbeAnnotationStatus as Status, ProbeCoordinates,
};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

#[cfg(test)]
#[path = "gene_probe_annotation_tests.rs"]
mod tests;

/// Session-only binding to the two explicitly chosen files. There is deliberately
/// no constructor from a portable audit (its paths and coordinates are untrusted).
#[derive(Debug)]
pub struct LiveProbeAudit(ProbeAnnotationAudit);

impl LiveProbeAudit {
    /// Run G13 against the displayed matrix, ignoring any embedded audit.
    pub fn check(
        report: &GeneHeatmapReport,
        request: &ProbeAnnotationRequest,
    ) -> Result<Self, String> {
        GentleEngine::audit_gene_probes(report, request).map(Self)
    }

    pub fn report(&self) -> &ProbeAnnotationAudit {
        &self.0
    }

    /// Recheck both sources before following a target, outside the project lock.
    pub fn recheck_sources(&self) -> Result<(), String> {
        let audit = &self.0;
        for (name, path, digest) in [
            (
                "Original mapping",
                &audit.request.original_path,
                &audit.original_sha256,
            ),
            (
                "Additional coordinates",
                &audit.request.coordinates_path,
                &audit.coordinates_sha256,
            ),
        ] {
            let path = Path::new(path);
            if !path
                .metadata()
                .is_ok_and(|m| m.is_file() && m.len() <= ANNOTATION_LIMIT)
                || !sha256_file_hex(path).is_ok_and(|hex| format!("sha256:{hex}") == *digest)
            {
                return Err(format!(
                    "{name} changed or unavailable. Check assignments again."
                ));
            }
        }
        Ok(())
    }

    /// Resolve a single corroborated assignment. The location cites the coordinate
    /// source; the original annotation digest remains separate on the G13 audit.
    pub fn checked_location(&self, feature_id: &str) -> Result<ProbeLocation, String> {
        let location = self.matched_location(feature_id)?;
        self.recheck_sources()?;
        Ok(location)
    }

    // Batch projection rechecks the same pair of files once, not once per probe.
    pub(super) fn matched_location(&self, feature_id: &str) -> Result<ProbeLocation, String> {
        let audit = &self.0;
        let index = audit
            .rows
            .binary_search_by(|row| row.feature_id.as_str().cmp(feature_id))
            .map_err(|_| "No such feature in the checked gene and column")?;
        let row = &audit.rows[index];
        if row.status != Status::Matched {
            return Err(format!("Cannot locate {}: {}", row.feature_id, row.reason));
        }
        let coords = row
            .coordinates
            .as_ref()
            .ok_or("Missing probe coordinates")?;
        Ok(ProbeLocation {
            feature_id: row.feature_id.clone(),
            annotation_sha256: audit.coordinates_sha256.clone(),
            chromosome: coords.chromosome.clone(),
            strand: coords.strand.clone(),
            exon_id: coords.exon_id.clone(),
            genome_id: Some(audit.request.genome_id.clone()),
            geometry: coords.geometry,
        })
    }
}

fn valid(value: &str) -> bool {
    !value.is_empty() && value.trim() == value && !value.chars().any(char::is_control)
}

// The original mapping may contain only part of the coordinate evidence.
// Compare what is declared on both sides; do not fill gaps by combining rows.
#[derive(Debug, PartialEq, Eq)]
struct Evidence {
    gene_id: Option<String>,
    symbol: Option<String>,
    chromosome: Option<String>,
    strand: Option<String>,
    exon: Option<String>,
    platform_id: Option<String>,
    parent_id: Option<String>,
    class: GeneLocusProbeClass,
    positions: [Option<usize>; 4],
}

fn differs<T: PartialEq>(a: &Option<T>, b: &Option<T>) -> bool {
    matches!((a,b), (Some(x), Some(y)) if x != y)
}

impl Evidence {
    fn parse(header: &StringRecord, row: &StringRecord, id: &str) -> Result<Self, String> {
        let get = |names: &[&str]| field(header, row, names);
        if get(&["feature_id", "probeset_id", "probeset_or_region_id"])?.is_none() {
            return Err("Missing feature ID".into());
        }
        let mut symbol = get(&["gene_symbol"])?;
        if let Some(raw) = get(&["geneassignment"])? {
            let symbols = GentleEngine::netaffx_assignment_symbols(raw);
            let name = *symbols.first().ok_or("Missing gene assignment")?;
            if symbols.len() != 1 || !valid(name) || symbol.is_some_and(|s| s != name) {
                return Err("Ambiguous or inconsistent geneassignment".into());
            }
            symbol = Some(name);
        }
        let number = |names: &[&str]| get(names)?.map(|s| position(Some(s), names[0])).transpose();
        let positions = [
            number(&["start", "start_1based"])?,
            number(&["stop", "end", "end_1based"])?,
            number(&["junction_start_edge"])?,
            number(&["junction_stop_edge"])?,
        ];
        if positions[2].is_some() != positions[3].is_some()
            || matches!(positions, [_, _, Some(a), Some(b)] if a == b)
        {
            return Err("Expected two distinct junction edges".into());
        }
        let mut class = GeneLocusProbeClass::classify("", id, positions[2].is_some()).0;
        for key in ["probeset_type", "probe_class", "type", "level"] {
            if let Some(raw) = get(&[key])? {
                let declared = GeneLocusProbeClass::classify(raw, "", false).0;
                if declared != GeneLocusProbeClass::Other {
                    if class != GeneLocusProbeClass::Other && class != declared {
                        return Err("Conflicting probe classes".into());
                    }
                    class = declared;
                }
            }
        }
        if class == GeneLocusProbeClass::Psr && positions[2].is_some() {
            return Err("An interval feature cannot supply junction edges".into());
        }
        if class != GeneLocusProbeClass::Juc
            && matches!(positions, [Some(a), Some(b), _, _] if a > b)
        {
            return Err("Reversed feature interval".into());
        }
        let gene_id = get(&["gene_id"])?;
        if [gene_id, symbol].into_iter().flatten().any(|token| {
            token.contains([';', ',', '|'])
                || token.contains("//")
                || token.chars().any(char::is_whitespace)
        }) {
            return Err("Expected one gene assignment".into());
        }
        let strand = get(&["strand"])?;
        if !matches!(strand, None | Some("+" | "-" | ".")) {
            return Err("Invalid strand".into());
        }
        Ok(Self {
            gene_id: gene_id.map(str::to_owned),
            symbol: symbol.map(str::to_owned),
            chromosome: get(&["chrom", "chromosome", "seqname"])?.map(str::to_owned),
            strand: strand.filter(|s| *s != ".").map(str::to_owned),
            exon: get(&["exon_id", "exon_ids"])?.map(str::to_owned),
            platform_id: get(&["platform_fsetid"])?.map(str::to_owned),
            parent_id: get(&["transcript_cluster_id", "parent_feature_id"])?.map(str::to_owned),
            class,
            positions,
        })
    }

    fn conflicts(&self, other: &Self) -> bool {
        differs(&self.gene_id, &other.gene_id)
            || differs(&self.symbol, &other.symbol)
            || differs(&self.chromosome, &other.chromosome)
            || differs(&self.strand, &other.strand)
            || differs(&self.exon, &other.exon)
            || differs(&self.platform_id, &other.platform_id)
            || differs(&self.parent_id, &other.parent_id)
            || (self.class != GeneLocusProbeClass::Other
                && other.class != GeneLocusProbeClass::Other
                && self.class != other.class)
            || self
                .positions
                .iter()
                .zip(&other.positions)
                .any(|(a, b)| differs(a, b))
    }
}

// Order-independent refusal: one contradictory row cannot be rescued by a later match.
#[derive(PartialEq, Eq, PartialOrd, Ord)]
enum Problem {
    Conflict(&'static str),
    Invalid(String),
    Ambiguous,
}

impl From<String> for Problem {
    fn from(reason: String) -> Self {
        Self::Invalid(reason)
    }
}

struct Probe<'a> {
    feature: &'a LimmaFeature,
    original: Option<Evidence>,
    additional: Option<(Evidence, ProbeCoordinates)>,
    original_rows: usize,
    coordinate_rows: usize,
    problem: Option<Problem>,
}

impl Probe<'_> {
    fn observe(
        &mut self,
        header: &StringRecord,
        row: &StringRecord,
        request: &ProbeAnnotationRequest,
        key: LimmaGeneColumn,
        original: bool,
    ) -> Result<(), Problem> {
        let id = &self.feature.feature_id;
        if field(header, row, &["genome_id"])?.is_some_and(|g| g != request.genome_id) {
            return Err(Problem::Conflict("Different genome ID"));
        }
        if field(header, row, &["coordinate_system"])?.is_some_and(|s| s != "one_based_inclusive") {
            return Err(Problem::Conflict("Different coordinate convention"));
        }
        let evidence = Evidence::parse(header, row, id)?;
        let token = match key {
            LimmaGeneColumn::GeneId => &evidence.gene_id,
            LimmaGeneColumn::GeneSymbol => &evidence.symbol,
        };
        if (original || token.is_some()) && token.as_ref() != self.feature.annotations.first()
            || evidence
                .gene_id
                .as_ref()
                .is_some_and(|s| s != &request.gene_id)
        {
            return Err(Problem::Conflict("Different gene assignment"));
        }
        if original {
            if self
                .original
                .as_ref()
                .is_some_and(|prior| prior != &evidence)
            {
                return Err(Problem::Ambiguous);
            }
            self.original = Some(evidence);
        } else {
            if self
                .original
                .as_ref()
                .is_some_and(|prior| prior.conflicts(&evidence))
            {
                return Err(Problem::Conflict(
                    "Supplement disagrees with original annotation",
                ));
            }
            let mut coordinates = parse_coordinates(header, row, id)?;
            coordinates.strand.clone_from(&evidence.strand);
            let geometry_class = match coordinates.geometry {
                ProbeGeometry::Interval(..) => GeneLocusProbeClass::Psr,
                ProbeGeometry::Junction(..) => GeneLocusProbeClass::Juc,
            };
            if self
                .original
                .iter()
                .chain([&evidence])
                .any(|e| e.class != GeneLocusProbeClass::Other && e.class != geometry_class)
            {
                return Err(Problem::Conflict(
                    "Incompatible interval and junction classes",
                ));
            }
            let candidate = (evidence, coordinates);
            if self
                .additional
                .as_ref()
                .is_some_and(|prior| prior != &candidate)
            {
                return Err(Problem::Ambiguous);
            }
            self.additional = Some(candidate);
        }
        Ok(())
    }

    fn finish(self, key: LimmaGeneColumn) -> ProbeAnnotationRow {
        let (status, reason, coordinates) = match (self.problem, self.original, self.additional) {
            (Some(Problem::Conflict(message)), _, _) => (Status::Conflict, message.into(), None),
            (Some(Problem::Invalid(message)), _, _) => (Status::Invalid, message, None),
            (Some(Problem::Ambiguous), _, _) => (
                Status::Ambiguous,
                "Non-identical rows for this feature".into(),
                None,
            ),
            (_, None, _) => (
                Status::Conflict,
                "Feature absent from original mapping".into(),
                None,
            ),
            (_, _, None) => (
                Status::Missing,
                "No exact feature_id in coordinate table".into(),
                None,
            ),
            (_, _, Some((e, coordinates))) => {
                if e.gene_id.is_some() || (key == LimmaGeneColumn::GeneSymbol && e.symbol.is_some())
                {
                    (
                        Status::Matched,
                        "Exact feature and gene assignment".into(),
                        Some(coordinates),
                    )
                } else {
                    (
                        Status::FeatureIdOnly,
                        "Exact feature ID only; gene assignment not corroborated".into(),
                        Some(coordinates),
                    )
                }
            }
        };
        ProbeAnnotationRow {
            feature_id: self.feature.feature_id.clone(),
            original_token: self.feature.annotations[0].clone(),
            saved_call: self.feature.status,
            original_rows: self.original_rows,
            coordinate_rows: self.coordinate_rows,
            status,
            reason,
            coordinates,
        }
    }
}

fn scan(
    bytes: &[u8],
    probes: &mut BTreeMap<&str, Probe<'_>>,
    request: &ProbeAnnotationRequest,
    key: LimmaGeneColumn,
    original: bool,
) -> Result<(), String> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .quoting(false)
        .from_reader(bytes);
    let header = reader.headers().map_err(|e| e.to_string())?.clone();
    if header.iter().collect::<BTreeSet<_>>().len() != header.len() {
        return Err("Duplicate annotation column".into());
    }
    // A parent transcript_cluster_id is never an alias for the measured feature.
    let index = header
        .iter()
        .position(|name| name == "feature_id")
        .ok_or("Annotation lacks feature_id")?;
    let mut any = false;
    for row in reader.records() {
        let row = row.map_err(|e| e.to_string())?;
        any = true;
        let id = &row[index];
        if !valid(id) {
            return Err("Invalid feature_id in annotation".into());
        }
        let Some(probe) = probes.get_mut(id) else {
            continue;
        };
        if original {
            probe.original_rows += 1;
        } else {
            probe.coordinate_rows += 1;
            // An inconsistent original cannot be repaired by any supplementary row.
            if probe.original.is_none() {
                continue;
            }
        }
        if let Err(problem) = probe.observe(&header, &row, request, key, original)
            && probe.problem.as_ref().is_none_or(|old| &problem < old)
        {
            probe.problem = Some(problem);
        }
    }
    if !any {
        return Err("No annotation rows".into());
    }
    Ok(())
}

impl GentleEngine {
    /// Audit all assigned features in one exact G8 cell, reading each chosen file once.
    pub(crate) fn audit_gene_probes(
        report: &GeneHeatmapReport,
        request: &ProbeAnnotationRequest,
    ) -> Result<ProbeAnnotationAudit, String> {
        if !valid(&request.genome_id) || matches!(request.genome_id.as_str(), "NA" | "---") {
            return Err("Declare the genome ID for the coordinate annotation".into());
        }
        let (i, column) = report
            .columns
            .iter()
            .enumerate()
            .find(|(_, c)| c.input.label == request.column)
            .ok_or("Unknown heatmap column")?;
        let source = column
            .limma
            .as_ref()
            .ok_or("No saved limma mapping in this column")?;
        if source
            .genome_id
            .as_ref()
            .is_some_and(|id| id != &request.genome_id)
        {
            return Err("Declared genome differs from the saved genome ID".into());
        }
        let cell = report
            .rows
            .iter()
            .find(|r| r.gene_id == request.gene_id)
            .and_then(|r| r.cells.get(i))
            .ok_or("Gene ID not present in the selected heatmap view")?;
        if cell.features.is_empty() {
            return Err("No assigned features in this cell".into());
        }
        let mut probes = BTreeMap::new();
        for feature in &cell.features {
            if feature.gene_id.as_ref() != Some(&request.gene_id) || feature.annotations.len() != 1
            {
                return Err("Expected one saved gene assignment per feature".into());
            }
            let probe = Probe {
                feature,
                original: None,
                additional: None,
                original_rows: 0,
                coordinate_rows: 0,
                problem: None,
            };
            if probes.insert(feature.feature_id.as_str(), probe).is_some() {
                return Err("Duplicate feature in saved gene cell".into());
            }
        }
        let original = read_annotation_bytes(Path::new(&request.original_path))?;
        let original_sha256 = sha256_prefixed_bytes(&original);
        if column.annotation_sha256.as_ref() != Some(&original_sha256) {
            return Err("Original annotation checksum differs from the saved contrast".into());
        }
        scan(&original, &mut probes, request, source.gene_column, true)?;
        drop(original);
        for probe in probes.values_mut().filter(|p| p.problem.is_some()) {
            probe.original = None;
        }
        let supplement = read_annotation_bytes(Path::new(&request.coordinates_path))?;
        let coordinates_sha256 = sha256_prefixed_bytes(&supplement);
        if original_sha256 == coordinates_sha256 {
            return Err("Choose a separate coordinate annotation, not the original mapping".into());
        }
        if request
            .expected_coordinates_sha256
            .as_ref()
            .is_some_and(|pin| pin != &coordinates_sha256)
        {
            return Err("Coordinate annotation checksum differs from the requested digest".into());
        }
        scan(&supplement, &mut probes, request, source.gene_column, false)?;
        Ok(ProbeAnnotationAudit {
            schema: PROBE_ANNOTATION_SCHEMA.into(),
            group: report.group.clone(),
            request: request.clone(),
            contrast: source.contrast.clone(),
            gene_column: source.gene_column,
            report_sha256: column.sha256.clone(),
            contrast_sha256: column
                .contrast_sha256
                .clone()
                .ok_or("Missing contrast digest")?,
            original_sha256,
            coordinates_sha256,
            rows: probes
                .into_values()
                .map(|p| p.finish(source.gene_column))
                .collect(),
        })
    }
}
