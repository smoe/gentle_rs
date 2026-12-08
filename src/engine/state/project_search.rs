//! Deterministic lookup over loaded records. Never reads a path or repairs project state.

use super::{
    CUTRUN_READ_REPORTS_METADATA_KEY, DOTPLOT_ANALYSIS_METADATA_KEY, EngineError, ErrorCode,
    GENE_SET_ARTIFACTS_METADATA_KEY, GentleEngine, PRIMER_DESIGN_REPORTS_METADATA_KEY,
    PROTEIN_DERIVATION_REPORTS_METADATA_KEY, REVERSE_TRANSLATION_REPORTS_METADATA_KEY,
    RNA_READ_REPORTS_METADATA_KEY, SEQUENCING_CONFIRMATION_REPORTS_METADATA_KEY,
    UNIPROT_PROJECTION_AUDIT_PARITY_REPORTS_METADATA_KEY,
    UNIPROT_PROJECTION_AUDIT_REPORTS_METADATA_KEY,
};
use crate::{
    digest_utils::{canonical_json_string, oligo_full_id, sha256_prefixed_str},
    feature_location::feature_fingerprint_sha256,
};
use gentle_protocol::project_search::*;
use serde::Serialize;
use serde_json::{Value, json};
use std::{collections::BTreeMap, io};

const MAX_HITS: usize = 100;
const MAX_PREVIEW_BYTES: usize = 32 * 1024;
const INVENTORY: &str = "primer_inventory";

// Store and collection are part of the locator, not paths or arbitrary JSON pointers.
#[derive(Clone, Copy)]
struct ReportCollection {
    store: &'static str,
    collection: &'static str,
    name: &'static str,
}

const fn collection(
    store: &'static str,
    collection: &'static str,
    name: &'static str,
) -> ReportCollection {
    ReportCollection {
        store,
        collection,
        name,
    }
}

const REPORTS: &[ReportCollection] = &[
    collection(
        PRIMER_DESIGN_REPORTS_METADATA_KEY,
        "reports",
        "Primer design",
    ),
    collection(
        PRIMER_DESIGN_REPORTS_METADATA_KEY,
        "qpcr_reports",
        "qPCR design",
    ),
    collection(
        PRIMER_DESIGN_REPORTS_METADATA_KEY,
        "terminal_exon_rt_primer_pools",
        "Terminal exon RT primer pool",
    ),
    collection(
        PRIMER_DESIGN_REPORTS_METADATA_KEY,
        "transcript_capture_pools",
        "Transcript capture pool",
    ),
    collection(
        PRIMER_DESIGN_REPORTS_METADATA_KEY,
        "primer_specificity_reports",
        "Primer specificity",
    ),
    collection(
        PRIMER_DESIGN_REPORTS_METADATA_KEY,
        "primer_specificity_multi_summaries",
        "Multi-reference primer specificity",
    ),
    collection(
        PRIMER_DESIGN_REPORTS_METADATA_KEY,
        "transcript_assay_panel_multi_reference_summaries",
        "Multi-reference assay panel specificity",
    ),
    collection(
        PRIMER_DESIGN_REPORTS_METADATA_KEY,
        "transcript_assay_panels",
        "Transcript assay panel",
    ),
    collection(
        PRIMER_DESIGN_REPORTS_METADATA_KEY,
        "transcript_assay_fallback_executions",
        "Transcript assay fallback",
    ),
    collection(
        PRIMER_DESIGN_REPORTS_METADATA_KEY,
        "external_primer_pair_imports",
        "External primer pairs",
    ),
    collection(
        PRIMER_DESIGN_REPORTS_METADATA_KEY,
        "restriction_cloning_handoffs",
        "Restriction cloning handoff",
    ),
    collection(
        RNA_READ_REPORTS_METADATA_KEY,
        "reports",
        "RNA read interpretation",
    ),
    collection(
        CUTRUN_READ_REPORTS_METADATA_KEY,
        "reports",
        "CUT&RUN read evidence",
    ),
    collection(
        SEQUENCING_CONFIRMATION_REPORTS_METADATA_KEY,
        "reports",
        "Sequencing confirmation",
    ),
    collection(
        PROTEIN_DERIVATION_REPORTS_METADATA_KEY,
        "reports",
        "Protein derivation",
    ),
    collection(
        REVERSE_TRANSLATION_REPORTS_METADATA_KEY,
        "reports",
        "Reverse translation",
    ),
    collection(
        UNIPROT_PROJECTION_AUDIT_REPORTS_METADATA_KEY,
        "reports",
        "UniProt projection audit",
    ),
    collection(
        UNIPROT_PROJECTION_AUDIT_PARITY_REPORTS_METADATA_KEY,
        "reports",
        "UniProt projection parity",
    ),
    collection(DOTPLOT_ANALYSIS_METADATA_KEY, "dotplots", "Dotplot"),
    collection(
        GENE_SET_ARTIFACTS_METADATA_KEY,
        "resolutions",
        "Gene-set resolution",
    ),
    collection(
        GENE_SET_ARTIFACTS_METADATA_KEY,
        "promoter_cohorts",
        "Gene-set promoter cohort",
    ),
    collection(
        GENE_SET_ARTIFACTS_METADATA_KEY,
        "cutrun_support_reports",
        "Gene-set CUT&RUN evidence",
    ),
    collection(
        DOTPLOT_ANALYSIS_METADATA_KEY,
        "flexibility_tracks",
        "Flexibility track",
    ),
];

const PAIR_ROLES: &[&str] = &["forward", "reverse"];
const ASSAY_ROLES: &[&str] = &["forward", "reverse", "probe"];

struct PrimerRows {
    rows: &'static str,
    roles: &'static [&'static str],
    sequence: &'static str,
}

impl PrimerRows {
    fn primer<'a>(&self, row: &'a Value, role: &str) -> Option<&'a Value> {
        if self.rows == "selected_assays" && role != "probe" {
            row.get("primer_pair")?.get(role)
        } else {
            row.get(role)
        }
    }

    fn label_and_aliases<'a>(&self, row: &'a Value, role: &str) -> &'a Value {
        if self.rows == "selected_assays" {
            &row["primer_pair_summary"][role]
        } else {
            &row["aliases"]
        }
    }
}

impl ReportCollection {
    fn id(self, id: &str) -> ProjectSearchReportId {
        ProjectSearchReportId {
            store: self.store.into(),
            collection: self.collection.into(),
            report_id: id.into(),
        }
    }

    fn caption(self, id: &str) -> String {
        format!("{} / {id}", self.name)
    }

    fn primer_rows(self) -> Option<PrimerRows> {
        if self.store != PRIMER_DESIGN_REPORTS_METADATA_KEY {
            return None;
        }
        match self.collection {
            "reports" => Some(PrimerRows {
                rows: "pairs",
                roles: PAIR_ROLES,
                sequence: "sequence",
            }),
            "qpcr_reports" => Some(PrimerRows {
                rows: "assays",
                roles: ASSAY_ROLES,
                sequence: "sequence",
            }),
            "external_primer_pair_imports" => Some(PrimerRows {
                rows: "pairs",
                roles: PAIR_ROLES,
                sequence: "sequence_5_to_3",
            }),
            "transcript_assay_panels" => Some(PrimerRows {
                rows: "selected_assays",
                roles: ASSAY_ROLES,
                sequence: "sequence",
            }),
            _ => None,
        }
    }
}

fn field<'a>(record: &'a Value, key: &str) -> &'a str {
    record.get(key).and_then(Value::as_str).unwrap_or_default()
}

fn record_sha256(value: &Value) -> Result<String, EngineError> {
    canonical_json_string(value)
        .map(|json| sha256_prefixed_str(&json))
        .map_err(|error| {
            EngineError::internal("Could not bind project search result").with_cause(error)
        })
}

fn not_found() -> EngineError {
    EngineError::new(
        ErrorCode::NotFound,
        "This project record is unavailable or has changed; search again",
    )
}

fn clipped(text: &str, chars: usize) -> String {
    let mut points = text.chars();
    let mut out: String = points.by_ref().take(chars).collect();
    if points.next().is_some() {
        out.push_str("...");
    }
    out
}

type SortKey = (u8, ProjectSearchKind, String, ProjectSearchTarget);

struct Search<'q> {
    query: &'q str,
    kind: Option<ProjectSearchKind>,
    matches: usize,
    hits: BTreeMap<SortKey, ProjectSearchHit>,
}

impl Search<'_> {
    fn includes(&self, kind: ProjectSearchKind) -> bool {
        self.kind.is_none_or(|filter| filter == kind)
    }

    fn consider<'a>(
        &mut self,
        kind: ProjectSearchKind,
        title: &str,
        fields: impl IntoIterator<Item = (&'a str, &'a str)>,
        source_and_target: impl FnOnce() -> Result<(String, ProjectSearchTarget), EngineError>,
    ) -> Result<(), EngineError> {
        let mut matched = None;
        for (name, value) in fields {
            let folded = value.to_lowercase();
            let rank = if folded == self.query {
                0
            } else if folded.starts_with(self.query) {
                1
            } else if folded.contains(self.query) {
                2
            } else {
                continue;
            };
            if matched.is_none_or(|(best, _, _)| rank < best) {
                matched = Some((rank, name, value));
                if rank == 0 {
                    break;
                }
            }
        }
        let Some((rank, name, value)) = matched else {
            return Ok(());
        };
        self.matches += 1;
        let prefix = (rank, kind, title.to_lowercase());
        if self.hits.len() == MAX_HITS
            && self.hits.last_key_value().is_some_and(|(key, _)| {
                (&key.0, &key.1, &key.2) < (&prefix.0, &prefix.1, &prefix.2)
            })
        {
            return Ok(());
        }
        let (source, target) = source_and_target()?;
        let key = (prefix.0, prefix.1, prefix.2, target.clone());
        self.hits.insert(
            key,
            ProjectSearchHit {
                kind,
                title: clipped(title, 240),
                source: clipped(&source, 240),
                matched_field: clipped(name, 100),
                matched_value: clipped(value, 240),
                target,
            },
        );
        if self.hits.len() > MAX_HITS {
            self.hits.pop_last();
        }
        Ok(())
    }
}

/// Stop the serializer at the view limit rather than copying an entire alignment or report.
fn detail_json(value: &impl Serialize) -> Result<(String, bool), EngineError> {
    #[derive(Default)]
    struct Bounded {
        bytes: Vec<u8>,
        truncated: bool,
    }
    impl io::Write for Bounded {
        fn write(&mut self, input: &[u8]) -> io::Result<usize> {
            let take = input.len().min(MAX_PREVIEW_BYTES - self.bytes.len());
            self.bytes.extend_from_slice(&input[..take]);
            if take != input.len() {
                self.truncated = true;
                return Err(io::Error::other("project search preview limit"));
            }
            Ok(take)
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let mut out = Bounded::default();
    if let Err(error) = serde_json::to_writer_pretty(&mut out, value)
        && !out.truncated
    {
        return Err(
            EngineError::internal("Could not render project search record").with_cause(error),
        );
    }
    Ok((
        String::from_utf8_lossy(&out.bytes).into_owned(),
        out.truncated,
    ))
}

impl GentleEngine {
    pub(crate) fn project_search(
        &self,
        request: ProjectSearchRequest,
    ) -> Result<ProjectSearchOutput, EngineError> {
        let response = match request {
            ProjectSearchRequest::Search { query, kind } => {
                self.find_project_records(query, kind)?
            }
            ProjectSearchRequest::Inspect { target } => ProjectSearchResponse::Inspect {
                detail: self.inspect_project_record(target)?,
            },
        };
        Ok(ProjectSearchOutput {
            schema: PROJECT_SEARCH_SCHEMA.into(),
            response,
        })
    }

    fn find_project_records(
        &self,
        query: String,
        kind: Option<ProjectSearchKind>,
    ) -> Result<ProjectSearchResponse, EngineError> {
        let query = query.trim().to_owned();
        if query.is_empty() || query.len() > 256 || query.chars().any(char::is_control) {
            return Err(EngineError::invalid_input(
                "Enter a nonempty project search term of at most 256 bytes without control characters",
            ));
        }
        let normalized = query.to_lowercase();
        let mut search = Search {
            query: &normalized,
            kind,
            matches: 0,
            hits: BTreeMap::new(),
        };
        if search.includes(ProjectSearchKind::Sequence)
            || search.includes(ProjectSearchKind::Feature)
            || search.includes(ProjectSearchKind::Primer)
        {
            for (id, dna) in &self.state.sequences {
                let title = dna.name().as_deref().unwrap_or(id);
                if search.includes(ProjectSearchKind::Sequence) {
                    search.consider(
                        ProjectSearchKind::Sequence,
                        title,
                        [
                            ("ID", id.as_str()),
                            ("Name", title),
                            ("Accession", dna.accession().unwrap_or_default()),
                            ("Description", dna.definition().unwrap_or_default()),
                        ],
                        || {
                            Ok((
                                format!("Loaded sequence / {id}"),
                                ProjectSearchTarget::Sequence { seq_id: id.clone() },
                            ))
                        },
                    )?;
                }
                if search.includes(ProjectSearchKind::Feature)
                    || search.includes(ProjectSearchKind::Primer)
                {
                    for (feature_index, feature) in dna.features().iter().enumerate() {
                        let feature_type: &str = feature.kind.as_ref();
                        let kind = if feature_type.eq_ignore_ascii_case("primer_bind") {
                            ProjectSearchKind::Primer
                        } else {
                            ProjectSearchKind::Feature
                        };
                        if !search.includes(kind) {
                            continue;
                        }
                        let label = Self::feature_display_label(feature, feature_index);
                        let fields = [("Label", label.as_str()), ("Feature type", feature_type)]
                            .into_iter()
                            .chain(feature.qualifiers.iter().filter_map(|(key, value)| {
                                Some((key.as_ref(), value.as_deref()?))
                            }));
                        search.consider(kind, &label, fields, || {
                            Ok((
                                format!("{id} / {} #{}", feature.kind, feature_index + 1),
                                ProjectSearchTarget::Feature {
                                    seq_id: id.clone(),
                                    feature_index,
                                    feature_sha256: feature_fingerprint_sha256(feature)?,
                                },
                            ))
                        })?;
                    }
                }
            }
        }
        if search.includes(ProjectSearchKind::Primer)
            && let Some(inventory) = self
                .state
                .metadata
                .get(INVENTORY)
                .and_then(|store| store.get("records"))
                .and_then(Value::as_object)
        {
            for (id, record) in inventory {
                let design = &record["design"];
                let sequence = field(design, "sequence_5_to_3");
                if sequence.is_empty() {
                    continue;
                }
                let oligo_id = oligo_full_id(sequence);
                search.consider(
                    ProjectSearchKind::Primer,
                    id,
                    [
                        ("Inventory ID", id.as_str()),
                        ("Sequence", sequence),
                        ("Oligo ID", &oligo_id),
                        ("Design report", field(&design["source"], "report_id")),
                        ("Template", field(design, "template")),
                    ],
                    || {
                        Ok((
                            format!("Primer inventory / {id}"),
                            ProjectSearchTarget::InventoryPrimer {
                                inventory_id: id.clone(),
                            },
                        ))
                    },
                )?;
            }
        }
        for &source in REPORTS {
            let primer_rows = search
                .includes(ProjectSearchKind::Primer)
                .then(|| source.primer_rows())
                .flatten();
            if !search.includes(ProjectSearchKind::Report) && primer_rows.is_none() {
                continue;
            }
            let Some(reports) = self
                .state
                .metadata
                .get(source.store)
                .and_then(|store| store.get(source.collection))
                .and_then(Value::as_object)
            else {
                continue;
            };
            for (id, report) in reports {
                if !report.is_object() {
                    continue;
                }
                if search.includes(ProjectSearchKind::Report) {
                    search.consider(
                        ProjectSearchKind::Report,
                        id,
                        [
                            ("Report ID", id.as_str()),
                            ("Report type", source.name),
                            ("Schema", field(report, "schema")),
                            ("Title", field(report, "title")),
                            ("Name", field(report, "name")),
                            ("Sequence ID", field(report, "seq_id")),
                            ("Template", field(report, "template")),
                        ],
                        || {
                            Ok((
                                source.caption(id),
                                ProjectSearchTarget::Report {
                                    report: source.id(id),
                                },
                            ))
                        },
                    )?;
                }
                if let Some(ref primers) = primer_rows
                    && let Some(records) = report.get(primers.rows).and_then(Value::as_array)
                {
                    for (row_index, row) in records.iter().enumerate() {
                        for &role in primers.roles {
                            let Some(primer) = primers.primer(row, role) else {
                                continue;
                            };
                            let sequence = field(primer, primers.sequence);
                            if sequence.is_empty() {
                                continue;
                            }
                            let oligo_id = oligo_full_id(sequence);
                            let aliases = primers.label_and_aliases(row, role);
                            let label = field(aliases, "display_label");
                            let title = if label.is_empty() {
                                primer_title(id, row_index, role)
                            } else {
                                format!("{label} / {}", primer_title(id, row_index, role))
                            };
                            search.consider(
                                ProjectSearchKind::Primer,
                                &title,
                                [
                                    ("Primer", title.as_str()),
                                    ("Report ID", id.as_str()),
                                    ("Role", role),
                                    ("Sequence", sequence),
                                    ("Oligo ID", &oligo_id),
                                    ("Template", field(report, "template")),
                                    ("Assay ID", field(row, "assay_id")),
                                    ("Label", label),
                                ]
                                .into_iter()
                                .chain(
                                    aliases
                                        .as_array()
                                        .or_else(|| aliases.get("aliases")?.as_array())
                                        .into_iter()
                                        .flatten()
                                        .filter_map(|alias| Some(("Alias", alias.as_str()?))),
                                ),
                                || {
                                    Ok((
                                        source.caption(id),
                                        ProjectSearchTarget::ReportPrimer {
                                            report: source.id(id),
                                            row_index,
                                            role: role.into(),
                                            record_sha256: record_sha256(primer)?,
                                        },
                                    ))
                                },
                            )?;
                        }
                    }
                }
            }
        }
        Ok(ProjectSearchResponse::Search {
            query,
            total_matches: search.matches,
            hits: search.hits.into_values().collect(),
        })
    }

    fn report_from_locator(
        &self,
        id: &ProjectSearchReportId,
    ) -> Result<(ReportCollection, &Value), EngineError> {
        let source = REPORTS
            .iter()
            .copied()
            .find(|source| source.store == id.store && source.collection == id.collection)
            .ok_or_else(|| {
                EngineError::invalid_input("Unsupported project search report collection")
            })?;
        let report = self
            .state
            .metadata
            .get(source.store)
            .and_then(|store| store.get(source.collection))
            .and_then(|records| records.get(&id.report_id))
            .filter(|report| report.is_object())
            .ok_or_else(not_found)?;
        Ok((source, report))
    }

    fn inspect_project_record(
        &self,
        target: ProjectSearchTarget,
    ) -> Result<ProjectSearchDetail, EngineError> {
        let (title, source, (preview, truncated)) = match &target {
            ProjectSearchTarget::Sequence { seq_id } => {
                let dna = self.state.sequences.get(seq_id).ok_or_else(not_found)?;
                let title = dna.name().as_ref().unwrap_or(seq_id).to_owned();
                let summary = json!({"seq_id": seq_id, "name": dna.name(), "accession": dna.accession(), "description": dna.definition(),
                    "length": dna.len(), "circular": dna.is_circular(), "feature_count": dna.features().len()});
                (
                    title,
                    format!("Loaded sequence / {seq_id}"),
                    detail_json(&summary)?,
                )
            }
            ProjectSearchTarget::Feature {
                seq_id,
                feature_index,
                feature_sha256,
            } => {
                let feature = self
                    .state
                    .sequences
                    .get(seq_id)
                    .and_then(|dna| dna.features().get(*feature_index))
                    .ok_or_else(not_found)?;
                if feature_fingerprint_sha256(feature)? != *feature_sha256 {
                    return Err(not_found());
                }
                (
                    Self::feature_display_label(feature, *feature_index),
                    format!("{seq_id} / {} #{}", feature.kind, feature_index + 1),
                    detail_json(feature)?,
                )
            }
            ProjectSearchTarget::InventoryPrimer { inventory_id } => {
                let record = self
                    .state
                    .metadata
                    .get(INVENTORY)
                    .and_then(|store| store.get("records"))
                    .and_then(|records| records.get(inventory_id))
                    .filter(|record| record.is_object())
                    .ok_or_else(not_found)?;
                (
                    inventory_id.clone(),
                    format!("Primer inventory / {inventory_id}"),
                    detail_json(record)?,
                )
            }
            ProjectSearchTarget::Report { report } => {
                let (source, value) = self.report_from_locator(report)?;
                (
                    report.report_id.clone(),
                    source.caption(&report.report_id),
                    detail_json(value)?,
                )
            }
            ProjectSearchTarget::ReportPrimer {
                report,
                row_index,
                role,
                record_sha256: expected,
            } => {
                let (source, value) = self.report_from_locator(report)?;
                let primers = source
                    .primer_rows()
                    .filter(|primers| primers.roles.contains(&role.as_str()))
                    .ok_or_else(not_found)?;
                let primer = value
                    .get(primers.rows)
                    .and_then(|rows| rows.get(*row_index))
                    .and_then(|row| primers.primer(row, role))
                    .filter(|primer| primer.is_object())
                    .ok_or_else(not_found)?;
                if record_sha256(primer)? != *expected {
                    return Err(not_found());
                }
                (
                    primer_title(&report.report_id, *row_index, role),
                    source.caption(&report.report_id),
                    detail_json(primer)?,
                )
            }
        };
        Ok(ProjectSearchDetail {
            title,
            source,
            target,
            preview,
            truncated,
        })
    }
}

fn primer_title(id: &str, index: usize, role: &str) -> String {
    format!("{id} / row {} / {role}", index + 1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna_sequence::DNAsequence;
    use crate::engine::{LifecycleRequest, Operation, ProjectState};
    use crate::engine_shell::{ShellCommand, execute_shell_command};

    fn search(query: &str, kind: Option<ProjectSearchKind>) -> ProjectSearchRequest {
        ProjectSearchRequest::Search {
            query: query.into(),
            kind,
        }
    }

    fn engine() -> GentleEngine {
        // Synthetic loaded records; deliberately repeat the report ID across stores.
        let mut dna = DNAsequence::from_sequence("ACGTACGTACGT").unwrap();
        dna.set_name("Shared synthetic sequence");
        dna.features_mut().extend(
            [
                ("misc_feature", "Shared annotation"),
                ("primer_bind", "Shared binding site"),
            ]
            .map(|(kind, label)| gb_io::seq::Feature {
                kind: kind.into(),
                location: gb_io::seq::Location::simple_range(2, 5),
                qualifiers: vec![
                    ("label".into(), Some(label.into())),
                    ("note".into(), Some("Local marker".into())),
                ],
            }),
        );
        let mut state = ProjectState::default();
        state.sequences.insert("synthetic-template".into(), dna);
        state.metadata.insert(PRIMER_DESIGN_REPORTS_METADATA_KEY.into(), json!({
            "reports": {"shared": {"schema": "synthetic-pcr", "template": "synthetic-template",
                "pairs": [{"forward": {"sequence": "AACCGGTT", "tm_c": 51.0}, "reverse": {"sequence": "TTAACCGG"}}]}},
            "qpcr_reports": {"shared": {"schema": "synthetic-qpcr",
                "assays": [{"probe": {"sequence": "GGGGCCCC"}}]}},
            "external_primer_pair_imports": {"synthetic-batch": {
                "seq_id": "synthetic-template", "pairs": [{"forward": {"sequence_5_to_3": "CCCCAAAA"}}]
            }},
            "transcript_assay_panels": {"synthetic-panel": {"selected_assays": [{
                "assay_id": "synthetic-assay", "primer_pair": {"forward": {"sequence": "CCCCGGGT", "length_bp": 8}},
                "primer_pair_summary": {"forward": {"display_label": "synthetic label", "aliases": ["synthetic alias"]}}
            }]}}
        }));
        state.metadata.insert(
            INVENTORY.into(),
            json!({"records": {"shared-tube": {
                "design": {"sequence_5_to_3": "ACGTAGTT", "source": {"report_id": "shared"}}
            }}}),
        );
        state.metadata.insert(
            "arbitrary_metadata".into(),
            json!({"reports": {"shared": {}}}),
        );
        GentleEngine::from_state(state)
    }

    fn hits(
        engine: &GentleEngine,
        request: ProjectSearchRequest,
    ) -> (usize, Vec<ProjectSearchHit>) {
        let ProjectSearchResponse::Search {
            total_matches,
            hits,
            ..
        } = engine.project_search(request).unwrap().response
        else {
            panic!("expected search results");
        };
        (total_matches, hits)
    }

    fn inspect(
        engine: &GentleEngine,
        target: ProjectSearchTarget,
    ) -> Result<ProjectSearchDetail, EngineError> {
        let ProjectSearchResponse::Inspect { detail } = engine
            .project_search(ProjectSearchRequest::Inspect { target })?
            .response
        else {
            panic!("expected one stored record");
        };
        Ok(detail)
    }

    #[test]
    fn project_search_finds_all_types_and_opens_exact_records_without_writing() {
        let mut engine = engine();
        let state = serde_json::to_value(engine.state()).unwrap();
        let revision = engine.mutation_revision();
        let request = search("  sHaReD  ", None);
        let op = Operation::SearchProject {
            request: request.clone(),
        };
        assert!(LifecycleRequest::Operation(&op).preserves_project_content());
        let command = ShellCommand::Op {
            payload: serde_json::to_string(&op).unwrap(),
        };
        assert!(!command.is_state_mutating());
        let out = execute_shell_command(&mut engine, &command).unwrap();
        assert!(!out.state_changed);
        assert_eq!(
            out.output["result"]["project_search"],
            serde_json::to_value(engine.project_search(request).unwrap()).unwrap()
        );

        for kind in [
            ProjectSearchKind::Sequence,
            ProjectSearchKind::Feature,
            ProjectSearchKind::Primer,
            ProjectSearchKind::Report,
        ] {
            let (_, rows) = hits(&engine, search("shared", Some(kind)));
            assert!(!rows.is_empty());
            assert!(
                rows.iter()
                    .all(|row| row.kind == kind && !row.source.is_empty())
            );
            for row in rows {
                let detail = inspect(&engine, row.target.clone()).unwrap();
                assert_eq!(detail.target, row.target);
                assert_eq!(detail.source, row.source);
                assert!(!detail.truncated);
                assert!(
                    serde_json::from_str::<Value>(&detail.preview)
                        .unwrap()
                        .is_object()
                );
            }
        }
        let (_, reports) = hits(&engine, search("shared", Some(ProjectSearchKind::Report)));
        assert_eq!(reports.len(), 2);
        assert_ne!(reports[0].target, reports[1].target);
        assert_ne!(reports[0].source, reports[1].source);
        assert_ne!(
            inspect(&engine, reports[0].target.clone()).unwrap().preview,
            inspect(&engine, reports[1].target.clone()).unwrap().preview
        );

        let (_, primers) = hits(&engine, search("AACCGGTT", Some(ProjectSearchKind::Primer)));
        assert_eq!(primers.len(), 1);
        assert!(
            matches!(primers[0].target, ProjectSearchTarget::ReportPrimer { ref role, .. } if role == "forward")
        );
        assert_eq!(
            hits(&engine, search("CCCCAAAA", Some(ProjectSearchKind::Primer))).0,
            1
        );
        let (_, panel_primers) = hits(
            &engine,
            search("synthetic alias", Some(ProjectSearchKind::Primer)),
        );
        assert_eq!(panel_primers.len(), 1);
        assert_eq!(panel_primers[0].matched_field, "Alias");
        let detail = inspect(&engine, panel_primers[0].target.clone()).unwrap();
        assert_eq!(
            serde_json::from_str::<Value>(&detail.preview).unwrap()["sequence"],
            "CCCCGGGT"
        );
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), state);
        assert_eq!(engine.mutation_revision(), revision);
        assert_eq!(engine.undo_available(), 0);
    }

    #[test]
    fn project_search_rejects_stale_records_and_non_project_locators() {
        let mut engine = engine();
        let (_, feature) = hits(
            &engine,
            search("local marker", Some(ProjectSearchKind::Feature)),
        );
        let (_, primer) = hits(&engine, search("AACCGGTT", Some(ProjectSearchKind::Primer)));
        engine
            .state
            .sequences
            .get_mut("synthetic-template")
            .unwrap()
            .features_mut()
            .swap(0, 1);
        engine
            .state
            .metadata
            .get_mut(PRIMER_DESIGN_REPORTS_METADATA_KEY)
            .unwrap()["reports"]["shared"]["pairs"][0]["forward"]["sequence"] = json!("TTAACCGG");
        for target in [feature[0].target.clone(), primer[0].target.clone()] {
            assert_eq!(
                inspect(&engine, target).unwrap_err().code,
                ErrorCode::NotFound
            );
        }
        let target = ProjectSearchTarget::Report {
            report: ProjectSearchReportId {
                store: "arbitrary_metadata".into(),
                collection: "reports".into(),
                report_id: "shared".into(),
            },
        };
        assert_eq!(
            inspect(&engine, target).unwrap_err().code,
            ErrorCode::InvalidInput
        );
        assert!(
            serde_json::from_value::<ProjectSearchRequest>(
                json!({"action":"search","query":"x","path":"/tmp"})
            )
            .is_err()
        );
        for query in [" ".into(), "x".repeat(257), "a\tb".into()] {
            assert_eq!(
                engine
                    .project_search(search(&query, None))
                    .unwrap_err()
                    .code,
                ErrorCode::InvalidInput
            );
        }
    }

    #[test]
    fn project_search_bounded_results_and_record_excerpt_are_deterministic() {
        let mut state = ProjectState::default();
        let reports = (0..105)
            .rev()
            .map(|rank| (format!("prefix-{rank:03}"), json!({})))
            .chain([(
                "prefix".into(),
                json!({"body": "abcd".repeat(MAX_PREVIEW_BYTES)}),
            )])
            .collect::<serde_json::Map<String, Value>>();
        state.metadata.insert(
            PRIMER_DESIGN_REPORTS_METADATA_KEY.into(),
            json!({"reports": reports}),
        );
        let engine = GentleEngine::from_state(state);
        let (total, rows) = hits(&engine, search("prefix", Some(ProjectSearchKind::Report)));
        assert_eq!(total, 106);
        assert_eq!(rows.len(), MAX_HITS);
        assert_eq!(rows[0].title, "prefix");
        assert_eq!(rows.last().unwrap().title, "prefix-098");
        assert_eq!(
            rows,
            hits(&engine, search("prefix", Some(ProjectSearchKind::Report))).1
        );
        let detail = inspect(&engine, rows[0].target.clone()).unwrap();
        assert!(detail.truncated);
        assert_eq!(detail.preview.len(), MAX_PREVIEW_BYTES);
    }
}
