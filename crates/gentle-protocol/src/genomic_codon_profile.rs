//! Portable native-genome codon observations and explicit protein alignments.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const REQUEST_SCHEMA: &str = "gentle.genomic_codon_profile_request.v1";
pub const REPORT_SCHEMA: &str = "gentle.genomic_codon_profile.v1";

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub schema: String,
    pub loci: Vec<Locus>,
    #[serde(default)]
    pub alignments: Vec<Alignment>,
    #[serde(default)]
    pub overlaps: Vec<Overlap>,
    #[serde(default)]
    pub include_svg: bool,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Locus {
    pub id: String,
    pub tax_id: u32,
    pub genetic_code_id: u32,
    pub reference: Reference,
    #[serde(default)]
    pub selected_transcripts: Vec<String>,
    #[serde(default)]
    pub additional_orfs: Vec<AdditionalOrf>,
    #[serde(default)]
    pub usage: Option<super::taxonomy::CodonOptimizationPreparationRequest>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Reference {
    EnsemblEntry {
        entry_id: String,
        assembly: String,
        lookup_sha256: String,
        sequence_sha256: String,
    },
    Inline {
        assembly: String,
        contig: String,
        start_1based: u64,
        /// Reference-forward genomic bases for the entire local interval.
        sequence: String,
        sequence_sha256: String,
        source: String,
        transcripts: Vec<Transcript>,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Interval {
    pub start_1based: u64,
    pub end_1based: u64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Transcript {
    pub id: String,
    pub version: Option<usize>,
    pub label: String,
    pub biotype: String,
    pub strand: i8,
    pub exons: Vec<Interval>,
    #[serde(default)]
    pub orfs: Vec<Orf>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AdditionalOrf {
    /// Exact transcript accession including its version.
    pub transcript: String,
    pub orf: Orf,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Orf {
    pub id: String,
    pub evidence: Evidence,
    pub source: String,
    pub geometry: Geometry,
    pub expected_length_aa: Option<usize>,
    pub expected_protein: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Evidence {
    Annotated,
    PredictedMapping,
    ObservedTranslation,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Geometry {
    /// The complete, declared transcript interval, including its terminal stop.
    TranscriptSpan {
        start_0based: usize,
        end_0based_exclusive: usize,
    },
    /// CDS endpoints in genomic coordinates; the source may omit the terminal stop.
    GenomicEndpoints {
        start_1based: u64,
        end_1based: u64,
    },
    Partial,
    Unresolved {
        reason: String,
    },
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TrackKey {
    pub locus: String,
    pub transcript: String,
    pub orf: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Relationship {
    Ortholog,
    Paralog,
    ProteinDomain,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AlignmentKind {
    Protein,
    PfamMatchColumns,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Alignment {
    pub id: String,
    pub source: String,
    pub kind: AlignmentKind,
    pub relationship: Relationship,
    pub members: Vec<AlignmentMember>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AlignmentMember {
    pub track: TrackKey,
    pub lineage: Option<String>,
    /// Uppercase residues and '-' gaps. Positions explicitly bind each match column.
    pub aligned: String,
    pub residues_1based: Vec<Option<usize>>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Overlap {
    pub id: String,
    pub first: TrackKey,
    pub second: TrackKey,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Report {
    pub schema: String,
    pub genomic_coordinates: String,
    pub metric: String,
    pub loci: Vec<LocusReport>,
    pub alignments: Vec<AlignmentReport>,
    pub overlaps: Vec<OverlapReport>,
    pub figures: Vec<Figure>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct LocusReport {
    pub id: String,
    pub assembly: String,
    pub contig: String,
    pub tax_id: u32,
    pub genetic_code_id: u32,
    pub interval: Interval,
    pub sources: Vec<SourceBinding>,
    pub usage: UsageEvidence,
    pub transcripts: Vec<TranscriptReport>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SourceBinding {
    pub source: String,
    pub sha256: String,
    pub retrieved_at_unix_ms: Option<String>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct UsageEvidence {
    pub status: String,
    pub sha256: Option<String>,
    pub source: Option<String>,
    pub version: Option<String>,
    pub derivation: Option<String>,
    pub compartment: Option<super::taxonomy::GeneticCodeCompartment>,
    pub taxonomy: Option<super::taxonomy::TaxonomySource>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TranscriptReport {
    pub transcript: String,
    pub label: String,
    pub biotype: String,
    pub strand: i8,
    pub exons: Vec<Interval>,
    pub status: String,
    pub reason: Option<String>,
    pub orfs: Vec<OrfReport>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct OrfReport {
    pub id: String,
    pub evidence: Evidence,
    pub source: String,
    pub status: String,
    pub reason: Option<String>,
    pub translation_check: Option<String>,
    pub codons: Vec<Codon>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CodonKind {
    Start,
    Internal,
    Stop,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Codon {
    pub index_1based: usize,
    pub triplet: String,
    pub residue: char,
    pub kind: CodonKind,
    /// Genomic coordinates in translation order, including across splice junctions.
    pub genomic_positions_1based: [u64; 3],
    pub usage: Option<Counts>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Counts {
    pub reference_count: String,
    pub reference_synonym_max_count: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AlignmentReport {
    pub id: String,
    pub kind: AlignmentKind,
    pub relationship: Relationship,
    pub source: String,
    pub members: Vec<AlignmentMember>,
    pub columns: Vec<Column>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Column {
    pub index_1based: usize,
    /// One entry per member; null is an explicit alignment gap.
    pub cells: Vec<Option<Codon>>,
    pub stats: ColumnStats,
    pub residue_strata: BTreeMap<char, ColumnStats>,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ColumnStats {
    pub eligible: usize,
    pub scored: usize,
    pub sum: f64,
    pub mean: Option<f64>,
    pub represented_lineages: Option<usize>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct OverlapReport {
    pub id: String,
    pub first: OverlapSide,
    pub second: OverlapSide,
    pub shared_bases: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct OverlapSide {
    pub track: TrackKey,
    pub included_codon_indices_1based: Vec<usize>,
    pub eligible: usize,
    pub scored: usize,
    pub mean: Option<f64>,
    pub min: Option<f64>,
    pub median: Option<f64>,
    pub max: Option<f64>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Figure {
    pub id: String,
    pub kind: String,
    pub svg: String,
}
