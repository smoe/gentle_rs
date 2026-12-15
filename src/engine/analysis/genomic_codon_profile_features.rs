//! Join reviewed, saved UniProt annotations to already projected native codons.

use super::*;
use crate::uniprot::{UniprotEntry, UniprotFeature, parse_swiss_prot_text};
use gentle_protocol::taxonomy::HostCodon;
use std::ops::Range;

// Missing key: no reference. Present but None: recorded zero, log undefined.
pub(super) type LogTable = BTreeMap<String, Option<LogScores>>;

pub(super) fn log_table(mapping: &[HostCodon], counts: &BTreeMap<String, u64>) -> LogTable {
    let mut families = BTreeMap::<&str, f64>::new();
    let mut sense = Vec::new();
    let mut total = 0.0;
    for row in mapping.iter().filter(|row| row.residue != "*") {
        let count = counts[&row.codon] as f64;
        total += count;
        *families.entry(&row.residue).or_default() += count;
        sense.push((row, count));
    }
    let mut expected = BTreeMap::<&str, f64>::new();
    for &(row, count) in &sense {
        if count > 0.0 {
            let p = count / families[row.residue.as_str()];
            *expected.entry(&row.residue).or_default() += p * p.log2();
        }
    }
    let size = sense.len() as f64;
    sense
        .into_iter()
        .map(|(row, count)| {
            let aa = row.residue.as_str();
            let scores = (count > 0.0).then(|| LogScores {
                synonymous_centered: (count / families[aa]).log2() - expected[aa],
                relative_to_mean_sense: (count * size / total).log2(),
            });
            (row.codon.clone(), scores)
        })
        .collect()
}

fn binding_status(entry: &UniprotEntry, isoform: &str, peptide: &str, tax_id: u32) -> &'static str {
    if entry.reviewed != Some(true) {
        return "not_reviewed";
    }
    let mut tax_ids = entry
        .raw_swiss_prot_text
        .lines()
        .filter_map(|line| line.strip_prefix("OX   "))
        .map(|s| {
            s.trim()
                .strip_prefix("NCBI_TaxID=")?
                .strip_suffix(';')?
                .parse::<u32>()
                .ok()
        });
    if tax_ids.next() != Some(Some(tax_id)) || tax_ids.next().is_some() {
        return "taxon_unresolved_or_mismatched";
    }
    let products = &entry.alternative_products;
    if !products.warnings.is_empty() {
        return "ambiguous_isoform";
    }
    if products.named_isoforms.is_empty() {
        if entry
            .raw_swiss_prot_text
            .lines()
            .any(|line| line.starts_with("CC   -!- ALTERNATIVE PRODUCTS:"))
        {
            return "ambiguous_isoform";
        }
        if isoform != entry.accession {
            return "isoform_mismatch";
        }
    } else {
        let displayed: Vec<_> = products
            .named_isoforms
            .iter()
            .filter(|p| p.sequence_status.as_deref() == Some("Displayed"))
            .collect();
        if displayed.len() != 1 {
            return "ambiguous_isoform";
        }
        if !displayed[0].isoform_ids.iter().any(|id| id == isoform) {
            return "isoform_mismatch";
        }
        if products
            .named_isoforms
            .iter()
            .filter(|p| p.isoform_ids.iter().any(|id| id == isoform))
            .count()
            != 1
        {
            return "ambiguous_isoform";
        }
    }
    if entry.sequence != peptide {
        return "peptide_mismatch";
    }
    "exact_peptide"
}

// The general FT parser also retains uncertain and isoform-qualified locations.
// Only exact single positions and contiguous, unqualified ranges bind here.
fn exact_range(feature: &UniprotFeature, length: usize) -> Option<Range<usize>> {
    let loc = &feature.interval;
    let (a, b) = (loc.start_aa?, loc.end_aa?);
    if loc.start_uncertain || loc.end_uncertain || a == 0 || a > b || b > length {
        return None;
    }
    if loc.raw_location != format!("{a}..{b}") && !(a == b && loc.raw_location == a.to_string()) {
        return None;
    }
    Some(a - 1..b)
}

fn windows(
    entry: &UniprotEntry,
    index: usize,
    flank: usize,
) -> Result<[Range<usize>; 3], &'static str> {
    let feature = &entry.features[index];
    if !matches!(
        feature.key.as_str(),
        "DOMAIN" | "REGION" | "TRANSMEM" | "TOPO_DOM"
    ) {
        return Err("unsupported_feature");
    }
    let length = entry.sequence.len();
    let core = exact_range(feature, length).ok_or("unresolved_bounds")?;
    let mut start = core.start.saturating_sub(flank);
    let mut end = core.end.saturating_add(flank).min(length);
    if feature.key == "TRANSMEM" && flank > 0 {
        for (i, other) in entry.features.iter().enumerate() {
            if i == index || other.key != "TRANSMEM" {
                continue;
            }
            let next = exact_range(other, length).ok_or("unresolved_neighbor")?;
            if next.end <= core.start {
                start = start.max(next.end);
            } else if next.start >= core.end {
                end = end.min(next.start);
            } else {
                return Err("overlapping_helices");
            }
        }
    }
    Ok([start..core.start, core.clone(), core.end..end])
}

fn summarize(region: &str, codons: &[Codon], logs: &LogTable) -> FeatureWindow {
    let mut window = FeatureWindow {
        region: region.into(),
        covered_residues: codons.len(),
        eligible: 0,
        scored: 0,
        missing: 0,
        zero_count: 0,
        gc3_fraction: None,
        amino_acid_counts: BTreeMap::new(),
        mean_bits: None,
        points: Vec::with_capacity(codons.len()),
    };
    let mut sum = LogScores::default();
    let mut gc3 = 0;
    for codon in codons {
        let (status, bits) = if codon.kind != CodonKind::Internal {
            ("excluded_start", None)
        } else {
            window.eligible += 1;
            *window.amino_acid_counts.entry(codon.residue).or_default() += 1;
            if matches!(codon.triplet.as_bytes()[2], b'G' | b'C') {
                gc3 += 1;
            }
            match logs.get(&codon.triplet) {
                None => {
                    window.missing += 1;
                    ("missing_reference", None)
                }
                Some(None) => {
                    window.zero_count += 1;
                    ("zero_count", None)
                }
                Some(Some(bits)) => {
                    window.scored += 1;
                    sum.synonymous_centered += bits.synonymous_centered;
                    sum.relative_to_mean_sense += bits.relative_to_mean_sense;
                    ("scored", Some(*bits))
                }
            }
        };
        window.points.push(FeaturePoint {
            residue_1based: codon.index_1based,
            shared: false,
            status: status.into(),
            bits,
            cumulative_bits: bits.map(|_| sum),
        });
    }
    if window.eligible != 0 {
        window.gc3_fraction = Some(gc3 as f64 / window.eligible as f64);
    }
    if window.scored != 0 {
        window.mean_bits = Some(LogScores {
            synonymous_centered: sum.synonymous_centered / window.scored as f64,
            relative_to_mean_sense: sum.relative_to_mean_sense / window.scored as f64,
        });
    }
    window
}

pub(super) fn compare(
    engine: &GentleEngine,
    loci: &[LocusReport],
    selections: Vec<FeatureSelection>,
    tables: &BTreeMap<String, LogTable>,
) -> Result<Vec<FeatureProfile>, EngineError> {
    let mut seen = BTreeSet::new();
    let mut budget = MAX_CODONS;
    let mut profiles = Vec::new();
    for selection in selections {
        let indices = &selection.feature_indices_1based;
        if !text(&selection.entry_id)
            || !text(&selection.isoform)
            || !seen.insert(selection.track.clone())
            || indices.is_empty()
            || indices.len() > 64
            || indices.iter().collect::<BTreeSet<_>>().len() != indices.len()
        {
            return Err(invalid(
                "Expected one selection per track with 1-64 distinct UniProt feature indices",
            ));
        }
        let (locus, orf) = track(loci, &selection.track)?;
        let saved = engine.get_uniprot_entry(&selection.entry_id)?;
        if saved.entry_id != selection.entry_id {
            return Err(invalid(
                "Use the exact stored UniProt entry ID, not an alias",
            ));
        }
        pin(
            &saved.raw_swiss_prot_text,
            &selection.uniprot_sha256,
            "UniProt record",
        )?;
        // The general parser stops at the first terminator. Do not mix its
        // peptide with taxon or product metadata from a later record.
        if saved
            .raw_swiss_prot_text
            .split_once("\n//")
            .is_none_or(|(_, tail)| !tail.trim().is_empty())
        {
            return Err(invalid("Expected exactly one complete UniProt record"));
        }
        let entry = parse_swiss_prot_text(&saved.raw_swiss_prot_text, &saved.source, None, None)
            .map_err(invalid)?;
        if indices.iter().any(|&i| i == 0 || i > entry.features.len()) {
            return Err(invalid(
                "UniProt feature index outside the saved feature table",
            ));
        }
        let peptide: String = orf
            .codons
            .iter()
            .filter(|c| c.kind != CodonKind::Stop)
            .map(|c| c.residue)
            .collect();
        let status = binding_status(&entry, &selection.isoform, &peptide, locus.tax_id);
        let mut features = Vec::new();
        if status == "exact_peptide" {
            let mut visits = vec![0u8; peptide.len()];
            for &i in indices {
                let source = &entry.features[i - 1];
                let mut row = FeatureObservation {
                    feature_index_1based: i,
                    kind: source.key.clone(),
                    raw_location: source.interval.raw_location.clone(),
                    note: source.note.clone(),
                    qualifiers: source.qualifiers.clone(),
                    status: "mapped".into(),
                    windows: vec![],
                };
                match windows(&entry, i - 1, selection.flank_residues) {
                    Err(reason) => row.status = reason.into(),
                    Ok(ranges) => {
                        for (region, range) in
                            ["n_flank", "core", "c_flank"].into_iter().zip(ranges)
                        {
                            budget = budget
                                .checked_sub(range.len())
                                .ok_or_else(|| invalid("Feature window codon budget exceeded"))?;
                            for n in &mut visits[range.clone()] {
                                *n += 1;
                            }
                            row.windows.push(summarize(
                                region,
                                &orf.codons[range],
                                &tables[&locus.id],
                            ));
                        }
                    }
                }
                features.push(row);
            }
            for row in &mut features {
                for window in &mut row.windows {
                    for point in &mut window.points {
                        point.shared = visits[point.residue_1based - 1] > 1;
                    }
                }
            }
        }
        profiles.push(FeatureProfile {
            selection,
            accession: entry.accession,
            source: entry.source,
            peptide_sha256: sha256_hex_str(&entry.sequence),
            status: status.into(),
            features,
        });
    }
    Ok(profiles)
}
