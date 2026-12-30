//! One-sided overrepresentation on audited G2 counts. No gene lookup or implicit universe.

use gentle_protocol::gene_set_groups::{
    GeneSetEnrichmentMethod, GeneSetEnrichmentRow, GeneSetEnrichmentStatistics,
    GeneSetEnrichmentStatus as Status, GeneSetEnrichmentSummary, GeneSetGroupOverlap,
    GeneSetGroupRow, GeneSetGroupStatus, GeneSetGroupsReport,
};

fn log_add(a: f64, b: f64) -> f64 {
    let high = a.max(b);
    high + (a.min(b) - high).exp().ln_1p()
}

/// ln P(X >= observed). Sum both sides relative to the weight at the observation.
/// Adjacent hypergeometric weights avoid factorials and subtraction from a rounded CDF.
fn log_upper_tail(population: usize, members: usize, draws: usize, observed: usize) -> f64 {
    let outside = population - members;
    let low = draws.saturating_sub(outside);
    if observed == low {
        return 0.0;
    }
    let log_ratio = |i: usize| {
        let numerator = (members - i) as f64 * (draws - i) as f64;
        let denominator = (i + 1) as f64 * (outside - (draws - i) + 1) as f64;
        (numerator / denominator).ln()
    };
    let mut upper = 0.0; // the observed weight is one
    let mut weight = 0.0;
    for i in observed..members.min(draws) {
        weight += log_ratio(i);
        upper = log_add(upper, weight);
    }
    let mut lower = f64::NEG_INFINITY;
    weight = 0.0;
    for i in (low..observed).rev() {
        weight -= log_ratio(i);
        lower = log_add(lower, weight);
    }
    -log_add(0.0, lower - upper)
}

fn eligible(row: &GeneSetGroupRow) -> Result<&GeneSetGroupOverlap, Status> {
    let Some(o) = &row.overlap else {
        return Err(Status::NoCounts);
    };
    if row.status == GeneSetGroupStatus::IdOnly {
        return Err(Status::IdOnly);
    }
    if row.status != GeneSetGroupStatus::Compared || row.needs_review {
        return Err(Status::ReviewRequired);
    }
    if o.foreground_total == o.background_total
        || o.background_hits == 0
        || o.background_hits == o.background_total
    {
        return Err(Status::NoContrast);
    }
    Ok(o)
}

fn probability(log_p: f64) -> Option<f64> {
    let value = log_p.exp();
    (value > 0.0).then_some(value)
}

fn calculate(
    report: &GeneSetGroupsReport,
    method: GeneSetEnrichmentMethod,
) -> (GeneSetEnrichmentSummary, Vec<GeneSetEnrichmentRow>) {
    let GeneSetEnrichmentMethod::HypergeometricBh = method;
    let family_size = report.groups.len();
    let mut results = Vec::with_capacity(family_size);
    let mut ranked = Vec::new();
    for (index, row) in report.groups.iter().enumerate() {
        let status = match eligible(row) {
            Err(status) => status,
            Ok(o) => {
                let raw = log_upper_tail(
                    o.background_total,
                    o.background_hits,
                    o.foreground_total,
                    o.foreground_hits,
                );
                let expected = o.foreground_total as f64 * o.background_hits as f64
                    / o.background_total as f64;
                ranked.push((index, raw, expected, o.foreground_hits));
                Status::Tested
            }
        };
        results.push(GeneSetEnrichmentRow {
            status,
            statistics: None,
        });
    }
    let summary = GeneSetEnrichmentSummary {
        method,
        family_size,
        tested_count: ranked.len(),
    };

    // Keep withheld rows in m (as conservative p=1 placeholders only for correction).
    // Reverse cumulative minima give ties the same adjusted value. Never reorder the report.
    ranked.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut adjusted: f64 = 0.0;
    for (rank, (index, raw, expected_hits, hits)) in ranked.into_iter().enumerate().rev() {
        adjusted = adjusted.min(raw + (family_size as f64 / (rank + 1) as f64).ln());
        results[index].statistics = Some(GeneSetEnrichmentStatistics {
            expected_hits,
            fold_enrichment: hits as f64 / expected_hits,
            p_value: probability(raw),
            log10_p_value: raw / std::f64::consts::LN_10,
            adjusted_p_value: probability(adjusted),
            log10_adjusted_p_value: adjusted / std::f64::consts::LN_10,
        });
    }
    (summary, results)
}

pub(super) fn annotate(report: &mut GeneSetGroupsReport, method: GeneSetEnrichmentMethod) {
    let (summary, results) = calculate(report, method);
    report.enrichment = Some(summary);
    for (row, result) in report.groups.iter_mut().zip(results) {
        row.enrichment = Some(result);
    }
}

fn same_result(a: &GeneSetEnrichmentRow, b: &GeneSetEnrichmentRow) -> bool {
    // Allow JSON and math-library rounding, not a change of scale or nullability.
    let close = |x: f64, y: f64| (x - y).abs() <= 1e-10 * x.abs().max(y.abs());
    // At p = 1 the logarithm is zero, so relative tolerance alone is insufficient.
    let same_log = |x: f64, y: f64| x <= 0.0 && ((x - y).abs() <= 1e-12 || close(x, y));
    let same_p = |x: Option<f64>, y: Option<f64>| match (x, y) {
        (None, None) => true,
        (Some(x), Some(y)) => x > 0.0 && x <= 1.0 && close(x, y),
        _ => false,
    };
    a.status == b.status
        && match (&a.statistics, &b.statistics) {
            (None, None) => true,
            (Some(x), Some(y)) => {
                close(x.expected_hits, y.expected_hits)
                    && close(x.fold_enrichment, y.fold_enrichment)
                    && same_p(x.p_value, y.p_value)
                    && same_p(x.adjusted_p_value, y.adjusted_p_value)
                    && same_log(x.log10_p_value, y.log10_p_value)
                    && same_log(x.log10_adjusted_p_value, y.log10_adjusted_p_value)
            }
            _ => false,
        }
}

impl super::GentleEngine {
    /// Validate saved statistics against the report's own counts, not a mutable external catalog.
    /// This does not authenticate the input data or attest to the choice of background.
    pub fn consistent_group_enrichment(report: &GeneSetGroupsReport) -> bool {
        let Some(summary) = &report.enrichment else {
            return report.groups.iter().all(|row| row.enrichment.is_none());
        };
        let n = report.background_gene_ids.len();
        if report.groups.iter().any(|row| {
            row.overlap.as_ref().is_some_and(|o| {
                o.background_total != n
                    || o.foreground_total == 0
                    || o.foreground_total > n
                    || o.background_hits > n
                    || o.foreground_hits > o.background_hits
                    || o.foreground_hits > o.foreground_total
                    || o.foreground_total - o.foreground_hits > n - o.background_hits
            })
        }) {
            return false;
        }
        let (expected, results) = calculate(report, summary.method);
        summary == &expected
            && report.groups.iter().zip(results).all(|(row, result)| {
                row.enrichment
                    .as_ref()
                    .is_some_and(|saved| same_result(saved, &result))
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gene_set_groups_enrichment_upper_tail_matches_subset_enumeration() {
        // Every subset of the chosen size is equally likely. No distribution formula in the oracle.
        for n in 1usize..=9 {
            for members in 0..=n {
                let group = (1usize << members) - 1;
                for draws in 0..=n {
                    let hits = (0..(1usize << n))
                        .filter(|set| set.count_ones() as usize == draws)
                        .map(|set| (set & group).count_ones() as usize)
                        .collect::<Vec<_>>();
                    for x in draws.saturating_sub(n - members)..=members.min(draws) {
                        let count = hits.iter().filter(|&&k| k >= x).count();
                        let expected = count as f64 / hits.len() as f64;
                        let actual = log_upper_tail(n, members, draws, x).exp();
                        assert!(
                            (actual - expected).abs() < 1e-12,
                            "{n}, {members}, {draws}, {x}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn gene_set_groups_enrichment_retains_small_and_underflowing_tails() {
        // Observing all marked items has probability 1 / choose(2k, k).
        let small = log_upper_tail(100, 50, 50, 50);
        assert!((probability(small).unwrap() / 9.911653021418339e-30 - 1.0).abs() < 1e-11);
        let tiny = log_upper_tail(2000, 1000, 1000, 1000);
        assert!(tiny.is_finite() && tiny < -1000.0);
        assert_eq!(probability(tiny), None);
    }
}
