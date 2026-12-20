//! Portable QuikChange-style overlapping-primer plasmid mutagenesis records.

use serde::{Deserialize, Serialize};

pub const SITE_DIRECTED_MUTAGENESIS_REPORT_SCHEMA: &str =
    "gentle.quikchange_style_plasmid_mutagenesis_report.v1";

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(default)]
pub struct SiteDirectedMutagenesisConstraints {
    pub min_primer_length_bp: usize,
    pub max_primer_length_bp: usize,
    pub target_tm_c: f64,
    pub min_gc_fraction: f64,
    pub max_gc_fraction: f64,
    pub candidate_limit: usize,
}

impl Default for SiteDirectedMutagenesisConstraints {
    fn default() -> Self {
        Self {
            min_primer_length_bp: 25,
            max_primer_length_bp: 45,
            target_tm_c: 78.0,
            min_gc_fraction: 0.30,
            max_gc_fraction: 0.70,
            candidate_limit: 5,
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct MutagenicPrimerPair {
    pub rank: usize,
    pub forward_sequence_5_to_3: String,
    pub reverse_sequence_5_to_3: String,
    pub length_bp: usize,
    pub mutation_offset_0based: usize,
    pub tm_c: f64,
    pub gc_fraction: f64,
    pub score: f64,
    pub warnings: Vec<String>,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub struct CdsSubstitutionConsequence {
    pub feature_label: String,
    pub strand: String,
    pub codon_number_1based: usize,
    pub reference_codon: String,
    pub alternate_codon: String,
    pub reference_amino_acid: String,
    pub alternate_amino_acid: String,
    pub consequence: String,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub struct DiagnosticRestrictionChange {
    pub enzyme: String,
    pub recognition_sequence: String,
    pub parent_site_count: usize,
    pub corrected_site_count: usize,
    pub interpretation: String,
}

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum MethylationApplicability {
    Applicable,
    NotApplicable,
    #[default]
    Unknown,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub struct DpniParentTemplateRemovalPlan {
    pub explicit_step: bool,
    pub methylation_applicability: MethylationApplicability,
    pub applicability_basis: String,
    pub target: String,
    pub limitation: String,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub struct SequencingVerificationPlan {
    pub required: bool,
    pub statement: String,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct SiteDirectedMutagenesisReport {
    pub schema: String,
    pub workflow_style: String,
    pub template_seq_id: String,
    pub output_seq_id: Option<String>,
    pub position_0based: usize,
    pub reference_base: char,
    pub desired_base: char,
    pub topology: String,
    pub predicted_pcr_product_form: String,
    pub expected_sequence_sha256: String,
    pub primer_tm_model: String,
    pub candidates: Vec<MutagenicPrimerPair>,
    pub cds_consequences: Vec<CdsSubstitutionConsequence>,
    pub unresolved_cds_features: Vec<String>,
    pub dpni_parent_template_removal: DpniParentTemplateRemovalPlan,
    pub diagnostic_restriction_changes: Vec<DiagnosticRestrictionChange>,
    pub sequencing_verification: SequencingVerificationPlan,
    pub warnings: Vec<String>,
    pub nonclaims: Vec<String>,
}
