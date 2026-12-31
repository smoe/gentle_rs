//! G12: sparse, within-column intersections of saved foreground hits.
//! Distinguish the reported selection, group membership and conflicting probe calls.

use super::*;
use gentle_protocol::gene_set_groups::LimmaFeatureStatus;

#[path = "gene_set_shared_genes_display.rs"]
mod display_shared;
#[cfg(test)]
#[path = "gene_set_shared_genes_tests.rs"]
mod tests;

const LIMIT: usize = 100_000;

fn error() -> EngineError {
    EngineError::invalid_input(
        "Shared genes overview exceeds 100000 cells, memberships or pair hits, or 64 MiB of repeated names. Use fewer groups or reports.",
    )
}

// A single gene may occur in many groups. Bound repeated text as well as row counts.
fn copy_name(name: &str, budget: &mut usize) -> Result<String, EngineError> {
    *budget = budget.checked_sub(name.len()).ok_or_else(error)?;
    Ok(name.into())
}

fn column_evidence(column: &HeatmapColumn) -> SharedGeneColumn {
    let limma = column.limma.as_deref();
    SharedGeneColumn {
        input: column.input.clone(),
        sha256: column.sha256.clone(),
        contrast_sha256: limma.map(|l| l.contrast_sha256.clone()),
        annotation_sha256: limma.map(|l| l.annotation_sha256.clone()),
        limma: limma.map(|l| l.request.clone()),
        missing_groups: Vec::new(),
        uncounted_groups: Vec::new(),
        id_only_groups: Vec::new(),
        review_groups: Vec::new(),
        conflicts_without_group: Vec::new(),
    }
}

fn collect_pairs(
    columns: &[SharedGeneColumn],
    rows: &[SharedGeneRow],
    budget: &mut usize,
) -> Result<Vec<SharedGenePair>, EngineError> {
    let mut remaining = LIMIT;
    let mut pairs = Vec::new();
    for (i, column) in columns.iter().enumerate() {
        let mut index = BTreeMap::<(&str, &str), Vec<String>>::new();
        for row in rows {
            let hits = &row.cells[i].hit_groups;
            // Check the whole fan-out before allocating a potentially quadratic index.
            let count = hits.len().saturating_mul(hits.len().saturating_sub(1)) / 2;
            remaining = remaining.checked_sub(count).ok_or_else(error)?;
            for (j, left) in hits.iter().enumerate() {
                for right in &hits[j + 1..] {
                    index
                        .entry((left.as_str(), right.as_str()))
                        .or_default()
                        .push(copy_name(&row.gene_id, budget)?);
                }
            }
        }
        let first = pairs.len();
        for ((left, right), gene_ids) in index {
            pairs.push(SharedGenePair {
                column: copy_name(&column.input.label, budget)?,
                left: copy_name(left, budget)?,
                right: copy_name(right, budget)?,
                gene_ids,
            });
        }
        // Stable ties retain the exact group-label order of the index.
        pairs[first..].sort_by_key(|pair| std::cmp::Reverse(pair.gene_ids.len()));
    }
    Ok(pairs)
}

impl GentleEngine {
    /// Summarise a validated G7 matrix without reopening sources or pooling contrasts.
    pub(crate) fn project_shared_genes(
        matrix: &GeneSetHeatmapReport,
    ) -> Result<SharedGeneOverview, EngineError> {
        let width = matrix.columns.len();
        let mut budget = 64 * 1024 * 1024;
        let mut columns: Vec<_> = matrix.columns.iter().map(column_evidence).collect();
        let mut ids = BTreeSet::new();
        let mut audits = Vec::new();
        for column in &matrix.columns {
            audits.extend([
                &column.background_check.foreground,
                &column.background_check.background,
            ]);
        }
        // Only a counted partition can establish membership. Conflicts are excluded
        // from the foreground by G6, so a hit-only index would silently lose them.
        for group in &matrix.rows {
            for (i, cell) in group.cells.iter().enumerate() {
                let col = &mut columns[i];
                let Some(source) = cell.source.as_deref() else {
                    col.missing_groups
                        .push(copy_name(&group.label, &mut budget)?);
                    continue;
                };
                if source.needs_review {
                    col.review_groups
                        .push(copy_name(&group.label, &mut budget)?);
                }
                let Some(o) = &source.overlap else {
                    col.uncounted_groups
                        .push(copy_name(&group.label, &mut budget)?);
                    continue;
                };
                if source.status == Status::IdOnly {
                    col.id_only_groups
                        .push(copy_name(&group.label, &mut budget)?);
                }
                audits.push(&source.group);
                let limma = matrix.columns[i].limma.as_deref();
                let conflicts = o.background_hit_gene_ids.iter().filter(|gene| {
                    limma.is_some_and(|l| l.conflicting_gene_ids.binary_search(gene).is_ok())
                });
                for gene in o.foreground_hit_gene_ids.iter().chain(conflicts) {
                    if !valid_label(gene) {
                        return Err(EngineError::invalid_input("Invalid group gene ID"));
                    }
                    ids.insert(gene);
                    if ids.len() * width > LIMIT {
                        return Err(error());
                    }
                }
            }
        }
        let mut limitations = matrix.limitations.clone();
        if matrix.rows.iter().any(|r| !r.limitations.is_empty()) {
            limitations.push("Some group labels are not comparable across columns. Inspect the original group cells.".into());
        }
        let incomplete = audits.iter().any(|a| a.context.is_none());
        audits.retain(|a| a.context.is_some() || a.index_evidence.is_some());
        let context = compare_contexts(&audits);
        if matches!(
            context,
            GeneSetContextComparison::Incompatible | GeneSetContextComparison::Invalid
        ) {
            return Err(EngineError::invalid_input(
                "Shared gene references or indexes conflict",
            ));
        }
        if incomplete
            || context == GeneSetContextComparison::Incomplete
            || columns.iter().any(|c| !c.id_only_groups.is_empty())
        {
            limitations.push("ID-only alignment where reference evidence is incomplete.".into());
        }
        if columns.iter().any(|c| !c.review_groups.is_empty()) {
            limitations.push("Some groups require review. Inspect the column details.".into());
        }
        if columns
            .iter()
            .any(|c| !c.missing_groups.is_empty() || !c.uncounted_groups.is_empty())
        {
            limitations.push("Missing or uncounted groups are excluded, not zero hits.".into());
        }

        let mut rows: Vec<_> = ids
            .iter()
            .map(|gene| SharedGeneRow {
                gene_id: (*gene).clone(),
                hit_columns: 0,
                max_hit_groups: 0,
                cells: matrix
                    .columns
                    .iter()
                    .map(|c| SharedGeneCell {
                        in_background: c.background_gene_ids.binary_search(gene).is_ok(),
                        member_groups: Vec::new(),
                        hit_groups: Vec::new(),
                        recorded_conflict: c
                            .limma
                            .as_ref()
                            .map(|l| l.conflicting_gene_ids.binary_search(gene).is_ok()),
                        opposing_probes: Vec::new(),
                    })
                    .collect(),
            })
            .collect();
        let index: BTreeMap<_, _> = ids
            .into_iter()
            .enumerate()
            .map(|(i, g)| (g.as_str(), i))
            .collect();
        let mut memberships = LIMIT;
        for group in &matrix.rows {
            for (i, cell) in group.cells.iter().enumerate() {
                let Some(o) = cell.source.as_ref().and_then(|s| s.overlap.as_ref()) else {
                    continue;
                };
                for gene in o
                    .background_hit_gene_ids
                    .iter()
                    .chain(&o.group_outside_background_gene_ids)
                {
                    let Some(&j) = index.get(gene.as_str()) else {
                        continue;
                    };
                    memberships = memberships.checked_sub(1).ok_or_else(error)?;
                    let cell = &mut rows[j].cells[i];
                    cell.member_groups
                        .push(copy_name(&group.label, &mut budget)?);
                    if o.foreground_hit_gene_ids.binary_search(gene).is_ok() {
                        cell.hit_groups.push(copy_name(&group.label, &mut budget)?);
                    }
                }
            }
        }
        for (i, source) in matrix.columns.iter().enumerate() {
            let Some(limma) = source.limma.as_deref() else {
                continue;
            };
            columns[i].conflicts_without_group = limma
                .conflicting_gene_ids
                .iter()
                .filter(|id| {
                    index
                        .get(id.as_str())
                        .is_none_or(|&j| rows[j].cells[i].member_groups.is_empty())
                })
                .cloned()
                .collect();
            genes::visit_features(limma, |feature| {
                if matches!(
                    feature.status,
                    LimmaFeatureStatus::Up | LimmaFeatureStatus::Down
                ) && let Some(&j) = feature.gene_id.as_deref().and_then(|id| index.get(id))
                    && rows[j].cells[i].recorded_conflict == Some(true)
                {
                    rows[j].cells[i].opposing_probes.push(feature.clone());
                }
            })?;
        }
        if columns
            .iter()
            .any(|c| !c.conflicts_without_group.is_empty())
        {
            limitations.push(
                "Some probe conflicts have no known group in their column. See the column details."
                    .into(),
            );
        }
        for row in &mut rows {
            for cell in &mut row.cells {
                cell.hit_groups.sort();
                cell.member_groups.sort();
                row.hit_columns += usize::from(!cell.hit_groups.is_empty());
                row.max_hit_groups = row.max_hit_groups.max(cell.hit_groups.len());
            }
        }
        let pairs = collect_pairs(&columns, &rows, &mut budget)?;
        // Within-column recurrence first, number of hit columns second, exact ID last.
        rows.sort_by_key(|row| std::cmp::Reverse((row.max_hit_groups, row.hit_columns)));
        Ok(SharedGeneOverview {
            schema: SHARED_GENES_SCHEMA.into(),
            columns,
            rows,
            pairs,
            limitations,
        })
    }
}
