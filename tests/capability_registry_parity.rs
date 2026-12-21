#[cfg(feature = "desktop-gui")]
use gentle::app::gui_prominent_glossary_entries;
use gentle::engine::GentleEngine;
use gentle_protocol::{
    AdapterSurfacing, CapabilityAdapter, CapabilityDescriptor, CapabilityMutation,
    CapabilitySource, CartoonProjectionMaturity, CollectionContextRequirement,
    CollectionLiftRejectionReason, CollectionLiftSupport, CollectionLiftingMode,
    CollectionSubjectKind, capability_parity_adapters, capability_registry, collection_lift_policy,
    collection_lift_policy_registry, shell_alias_registry,
};
use serde::Deserialize;
use serde_json::Value;
use std::{
    collections::{BTreeMap, BTreeSet},
    process::Command,
};

#[derive(Debug, Deserialize)]
struct Glossary {
    commands: Vec<GlossaryCommand>,
}

#[test]
fn cartoon_projection_is_explicit_and_defaults_to_absent_for_legacy_rows() {
    let row = capability_registry()
        .iter()
        .find(|row| row.source == CapabilitySource::EngineOperation && row.name == "SaveFile")
        .unwrap();
    let mut json = serde_json::to_value(row).unwrap();
    assert_eq!(json["cartoon_projection"], "absent");
    json.as_object_mut().unwrap().remove("cartoon_projection");
    let legacy: CapabilityDescriptor = serde_json::from_value(json.clone()).unwrap();
    assert_eq!(legacy.cartoon_projection, CartoonProjectionMaturity::Absent);
    assert_eq!(&legacy, row);

    for (level, name) in [
        (CartoonProjectionMaturity::Absent, "absent"),
        (CartoonProjectionMaturity::Summary, "summary"),
        (CartoonProjectionMaturity::Interactive, "interactive"),
        (CartoonProjectionMaturity::Verified, "verified"),
    ] {
        assert_eq!(level.as_str(), name);
        assert_eq!(serde_json::to_value(level).unwrap(), name);
        json["cartoon_projection"] = Value::String(name.into());
        let parsed: CapabilityDescriptor = serde_json::from_value(json.clone()).unwrap();
        assert_eq!(parsed.cartoon_projection, level);
    }
    json["cartoon_projection"] = Value::String("unknown".into());
    assert!(serde_json::from_value::<CapabilityDescriptor>(json).is_err());

    let matrix = gentle_protocol::render_gui_cli_mcp_parity_matrix_markdown();
    assert!(matrix.contains("| Capability | Source | Cartoon projection | GUI |"));
    assert!(matrix.contains("| SaveFile | engine-operation | absent |"));
}

#[test]
fn cartoon_projection_is_interactive_for_quikchange_pending_native_verification() {
    let registry = capability_registry();
    assert!(
        !registry
            .iter()
            .any(|row| row.cartoon_projection == CartoonProjectionMaturity::Verified)
    );
    let quikchange = registry
        .iter()
        .find(|row| {
            row.source == CapabilitySource::EngineOperation
                && row.name == "QuikChangeStylePlasmidMutagenesis"
        })
        .unwrap();
    assert_eq!(
        quikchange.cartoon_projection,
        CartoonProjectionMaturity::Interactive
    );

    let matrix = gentle_protocol::render_gui_cli_mcp_parity_matrix_markdown();
    assert!(matrix.lines().any(|line| {
        line.starts_with("| QuikChangeStylePlasmidMutagenesis | engine-operation | interactive |")
    }));
}

#[test]
fn sequence_design_registry_family_is_external_without_reclassifying_controls() {
    for (source, name, expected) in [
        (
            CapabilitySource::EngineOperation,
            "PlanDnaSequenceDesign",
            CapabilityMutation::External,
        ),
        (
            CapabilitySource::GlossaryCommand,
            "sequence-design plan",
            CapabilityMutation::External,
        ),
        (
            CapabilitySource::EngineOperation,
            "ApplyDnaSequenceDesign",
            CapabilityMutation::Mutating,
        ),
        (
            CapabilitySource::EngineOperation,
            "SaveFile",
            CapabilityMutation::ReadOnly,
        ),
        (
            CapabilitySource::EngineOperation,
            "EvaluateGenomeEditIntent",
            CapabilityMutation::ReadOnly,
        ),
    ] {
        let row = capability_registry()
            .iter()
            .find(|row| row.source == source && row.name == name)
            .unwrap();
        assert_eq!(row.mutating, expected, "{name}");
    }
}

#[derive(Debug, Deserialize)]
struct GlossaryCommand {
    path: String,
    summary: String,
    interfaces: Vec<String>,
    #[serde(default)]
    engine_operations: Vec<String>,
}

#[test]
fn mcp_op_glossary_commands_are_advertised_by_the_operation_tool() {
    let tools = gentle::mcp_server::mcp_tool_list_for_capability_surface_tests();
    let operation_tools = tools
        .as_array()
        .expect("tools/list array")
        .iter()
        .filter(|tool| tool["name"] == "op")
        .collect::<Vec<_>>();
    assert_eq!(operation_tools.len(), 1, "one generic operation tool");
    let operation_tool = operation_tools[0];
    assert_eq!(operation_tool["mutating"], true);
    let paths = operation_tool["commandPaths"]
        .as_array()
        .expect("op commandPaths array")
        .iter()
        .map(|path| path.as_str().expect("command path string").to_string())
        .collect::<BTreeSet<_>>();
    assert!(paths.contains("op"), "retain the generic operation route");
    let commands = glossary_commands()
        .into_iter()
        .filter(|command| command.interfaces.iter().any(|name| name == "mcp-op"))
        .collect::<Vec<_>>();
    assert!(!commands.is_empty(), "retain declared mcp-op routes");
    for command in commands {
        assert!(
            paths.contains(&command.path),
            "declared mcp-op command `{}` is absent from op tools/list commandPaths",
            command.path
        );
    }
}

#[derive(Debug, Deserialize)]
struct ParityMatrixOverrides {
    overrides: Vec<ParityMatrixOverride>,
}

#[derive(Debug, Deserialize)]
struct ParityMatrixOverride {
    source: CapabilitySource,
    name: String,
    adapter: CapabilityAdapter,
    surfacing: AdapterSurfacing,
    reason: String,
}

#[derive(Debug, Deserialize)]
struct ClawBioIntents {
    routes: Vec<ClawBioRoute>,
}

#[derive(Debug, Deserialize)]
struct ClawBioRoute {
    intent_id: String,
}

struct UndocumentedArraysSubcommand {
    path: &'static str,
    reason: &'static str,
}

const UNDOCUMENTED_ARRAYS_SUBCOMMANDS: &[UndocumentedArraysSubcommand] = &[
    UndocumentedArraysSubcommand {
        path: "arrays interpret-probe-region-evidence",
        reason: "Deferred from Unit 5; richer interpretation remains in the DNA-window inspector for now.",
    },
];

const PREEXISTING_UNDOCUMENTED_ARRAYS_SUBCOMMANDS: &[UndocumentedArraysSubcommand] = &[
    UndocumentedArraysSubcommand {
        path: "arrays render-probe-region-evidence-svg",
        reason: "Preexisting evidence-panel SVG route needs a separate glossary/classification review.",
    },
    UndocumentedArraysSubcommand {
        path: "arrays run-probe-region-backend",
        reason: "Preexisting explicit-confirmation backend route needs a separate glossary/classification review.",
    },
];

fn glossary_commands() -> Vec<GlossaryCommand> {
    let glossary: Glossary =
        serde_json::from_str(include_str!("../docs/glossary.json")).expect("parse glossary");
    glossary.commands
}

fn interfaces_by_path(commands: &[GlossaryCommand]) -> BTreeMap<String, BTreeSet<String>> {
    let mut interfaces_by_path = BTreeMap::new();
    for command in commands {
        let interfaces = interfaces_by_path
            .entry(command.path.clone())
            .or_insert_with(BTreeSet::new);
        interfaces.extend(command.interfaces.iter().cloned());
    }
    interfaces_by_path
}

fn canonical_arrays_subcommand_paths_from_parser() -> BTreeSet<String> {
    let source = include_str!("../src/engine_shell.rs");
    let arrays_start = source
        .find("        \"arrays\" => {")
        .expect("find arrays parser arm");
    let cache_start = source[arrays_start..]
        .find("\n        \"cache\" => parse_cache_command(tokens),")
        .map(|offset| arrays_start + offset)
        .expect("find command arm after arrays parser arm");
    source[arrays_start..cache_start]
        .lines()
        .filter_map(|line| {
            let canonical_arm_prefix = "                \"";
            line.strip_prefix(canonical_arm_prefix)
                .and_then(|rest| rest.split('"').next())
                .filter(|token| !token.is_empty())
                .map(|token| format!("arrays {token}"))
        })
        .collect()
}

fn parity_matrix_overrides() -> Vec<ParityMatrixOverride> {
    let parsed: ParityMatrixOverrides =
        serde_json::from_str(include_str!("../docs/parity_matrix_overrides.json"))
            .expect("parse parity matrix overrides");
    parsed.overrides
}

fn override_reason<'a>(
    overrides: &'a [ParityMatrixOverride],
    source: CapabilitySource,
    name: &str,
    adapter: CapabilityAdapter,
) -> Option<&'a str> {
    overrides
        .iter()
        .find(|entry| entry.source == source && entry.name == name && entry.adapter == adapter)
        .or_else(|| {
            overrides.iter().find(|entry| {
                entry.source == source && entry.name == "*" && entry.adapter == adapter
            })
        })
        .map(|entry| entry.reason.as_str())
}

fn expected_surfacing_without_overrides(
    command: &GlossaryCommand,
    adapter: CapabilityAdapter,
    interfaces_by_path: &BTreeMap<String, BTreeSet<String>>,
    mcp_command_paths: &BTreeSet<String>,
) -> AdapterSurfacing {
    let interfaces = interfaces_by_path
        .get(&command.path)
        .expect("glossary path interface index");
    // These catalog services use explicit shared-shell candidates rather than
    // biological engine operations; keep the expected routes independent of
    // the registry implementation under test.
    let catalog_shell_route = matches!(
        command.path.as_str(),
        "catalog doctor" | "catalog search" | "catalog updates preview" | "catalog updates apply"
    );
    match adapter {
        CapabilityAdapter::Gui => {
            if interfaces.contains("gui-menu") {
                AdapterSurfacing::Prominent
            } else if interfaces.contains("gui-shell") {
                AdapterSurfacing::ShellPassthrough
            } else {
                AdapterSurfacing::Gap
            }
        }
        CapabilityAdapter::Cli => {
            if interfaces.contains("cli-direct") {
                AdapterSurfacing::Prominent
            } else if interfaces.contains("cli-shell") || !command.engine_operations.is_empty() {
                AdapterSurfacing::ShellPassthrough
            } else {
                AdapterSurfacing::Gap
            }
        }
        CapabilityAdapter::Mcp => {
            if interfaces.contains("mcp") || mcp_command_paths.contains(&command.path) {
                AdapterSurfacing::Prominent
            } else if !command.engine_operations.is_empty() || catalog_shell_route {
                AdapterSurfacing::ShellPassthrough
            } else {
                AdapterSurfacing::Gap
            }
        }
        CapabilityAdapter::Js => {
            if interfaces.contains("js") {
                AdapterSurfacing::Prominent
            } else if !command.engine_operations.is_empty() || catalog_shell_route {
                AdapterSurfacing::ShellPassthrough
            } else {
                AdapterSurfacing::Gap
            }
        }
        CapabilityAdapter::Lua => {
            if interfaces.contains("lua") {
                AdapterSurfacing::Prominent
            } else if !command.engine_operations.is_empty() || catalog_shell_route {
                AdapterSurfacing::ShellPassthrough
            } else {
                AdapterSurfacing::Gap
            }
        }
        CapabilityAdapter::Clawbio => AdapterSurfacing::Gap,
    }
}

fn expected_surfacing(
    command: &GlossaryCommand,
    adapter: CapabilityAdapter,
    interfaces_by_path: &BTreeMap<String, BTreeSet<String>>,
    mcp_command_paths: &BTreeSet<String>,
    overrides: &[ParityMatrixOverride],
) -> AdapterSurfacing {
    let surfacing = expected_surfacing_without_overrides(
        command,
        adapter,
        interfaces_by_path,
        mcp_command_paths,
    );
    if override_reason(
        overrides,
        CapabilitySource::GlossaryCommand,
        &command.path,
        adapter,
    )
    .is_some()
    {
        assert!(
            !surfacing.is_reachable(),
            "override for `{}` on {:?} must not demote {:?}",
            command.path,
            adapter,
            surfacing
        );
        AdapterSurfacing::NotApplicable
    } else {
        surfacing
    }
}

fn command_descriptor<'a>(
    registry: &'a [CapabilityDescriptor],
    command: &GlossaryCommand,
    interfaces_by_path: &BTreeMap<String, BTreeSet<String>>,
    mcp_command_paths: &BTreeSet<String>,
    overrides: &[ParityMatrixOverride],
) -> &'a CapabilityDescriptor {
    registry
        .iter()
        .find(|descriptor| {
            descriptor.source == CapabilitySource::GlossaryCommand
                && descriptor.name == command.path
                && capability_parity_adapters().iter().all(|adapter| {
                    descriptor.surfacing_for_adapter(*adapter)
                        == expected_surfacing(
                            command,
                            *adapter,
                            interfaces_by_path,
                            mcp_command_paths,
                            overrides,
                        )
                })
        })
        .unwrap_or_else(|| {
            panic!(
                "missing registry entry for glossary command `{}`",
                command.path
            )
        })
}

#[test]
fn collection_lift_policies_attach_only_to_existing_capabilities() {
    let registry = capability_registry();
    for entry in collection_lift_policy_registry() {
        let descriptor = registry
            .iter()
            .find(|descriptor| descriptor.source == entry.source && descriptor.name == entry.name)
            .unwrap_or_else(|| {
                panic!(
                    "collection lift policy references missing {:?} capability `{}`",
                    entry.source, entry.name
                )
            });
        assert_eq!(
            descriptor.collection_lift_policies, entry.subjects,
            "capability descriptor must expose its collection policies"
        );
    }

    for (source, name) in [
        (
            CapabilitySource::EngineOperation,
            "AssessPrimerPairSpecificity",
        ),
        (CapabilitySource::GlossaryCommand, "primers specificity"),
        (
            CapabilitySource::GlossaryCommand,
            "collections run primer-specificity",
        ),
    ] {
        for subject_kind in [
            CollectionSubjectKind::GeneSetResolution,
            CollectionSubjectKind::ProjectSequences,
        ] {
            let policy = collection_lift_policy(source, name, subject_kind).unwrap_or_else(|| {
                panic!("missing collection specificity policy for {source:?} `{name}`")
            });
            assert!(matches!(
                policy.support,
                CollectionLiftSupport::Supported {
                    mode: CollectionLiftingMode::Map,
                    ..
                }
            ));
            assert_eq!(
                policy.context_requirement,
                if subject_kind == CollectionSubjectKind::GeneSetResolution {
                    CollectionContextRequirement::Homogeneous
                } else {
                    CollectionContextRequirement::ContextAgnostic
                }
            );
        }
    }

    for (source, name) in [
        (
            CapabilitySource::EngineOperation,
            "BuildGeneSetPromoterCohort",
        ),
        (
            CapabilitySource::GlossaryCommand,
            "gene-sets promoter-cohort",
        ),
    ] {
        let policy = collection_lift_policy(source, name, CollectionSubjectKind::GeneSetResolution)
            .unwrap_or_else(|| {
                panic!("missing promoter collection policy for {source:?} `{name}`")
            });
        assert_eq!(
            policy.context_requirement,
            CollectionContextRequirement::Homogeneous
        );
    }

    for (source, name) in [
        (CapabilitySource::EngineOperation, "CreateGeneSetPool"),
        (CapabilitySource::GlossaryCommand, "gene-sets create-pool"),
    ] {
        let policy = collection_lift_policy(source, name, CollectionSubjectKind::GeneSetResolution)
            .unwrap_or_else(|| panic!("missing gene-set pool policy for {source:?} `{name}`"));
        assert!(matches!(
            policy.support,
            CollectionLiftSupport::Supported {
                mode: CollectionLiftingMode::Combine,
                ref result_payload_kind,
            } if result_payload_kind == "gentle.gene_set_pool_creation.v1"
        ));
        assert_eq!(
            policy.context_requirement,
            CollectionContextRequirement::ContextAgnostic
        );
    }
}

#[test]
fn logical_gene_set_is_not_silently_treated_as_a_physical_pool() {
    for capability_name in ["ExportPool", "ExportPoolCollection", "RenderPoolGelSvg"] {
        let policy = collection_lift_policy(
            CapabilitySource::EngineOperation,
            capability_name,
            CollectionSubjectKind::GeneSetResolution,
        )
        .unwrap_or_else(|| panic!("missing gene-set rejection for {capability_name}"));
        assert!(matches!(
            &policy.support,
            CollectionLiftSupport::Rejected {
                reason: CollectionLiftRejectionReason::RequiresPhysicalPool,
                ..
            }
        ));
    }
}

#[test]
fn physical_container_pool_actions_are_declared_as_context_agnostic_combines() {
    for (source, name) in [
        (CapabilitySource::EngineOperation, "ExportPoolCollection"),
        (
            CapabilitySource::GlossaryCommand,
            "collections run export-pool",
        ),
        (CapabilitySource::EngineOperation, "RenderPoolGelSvg"),
        (CapabilitySource::GlossaryCommand, "render-pool-gel-svg"),
    ] {
        let policy = collection_lift_policy(source, name, CollectionSubjectKind::Container)
            .unwrap_or_else(|| panic!("missing container combine policy for {source:?} `{name}`"));
        assert!(matches!(
            policy.support,
            CollectionLiftSupport::Supported {
                mode: CollectionLiftingMode::Combine,
                ..
            }
        ));
        assert_eq!(
            policy.context_requirement,
            CollectionContextRequirement::ContextAgnostic
        );
    }
}

#[test]
fn serial_arrangement_gel_actions_are_declared_as_context_agnostic_arranges() {
    for (source, name) in [
        (CapabilitySource::EngineOperation, "RenderPoolGelSvg"),
        (CapabilitySource::GlossaryCommand, "render-pool-gel-svg"),
    ] {
        let arrangement = collection_lift_policy(source, name, CollectionSubjectKind::Arrangement)
            .unwrap_or_else(|| panic!("missing arrangement gel policy for {source:?} `{name}`"));
        assert!(matches!(
            arrangement.support,
            CollectionLiftSupport::Supported {
                mode: CollectionLiftingMode::Arrange,
                ref result_payload_kind,
            } if result_payload_kind == "gentle.pool_gel_svg.v1"
        ));
        assert_eq!(
            arrangement.context_requirement,
            CollectionContextRequirement::ContextAgnostic
        );

        let project = collection_lift_policy(source, name, CollectionSubjectKind::ProjectSequences)
            .unwrap_or_else(|| {
                panic!("missing project-sequence gel policy for {source:?} `{name}`")
            });
        assert!(matches!(
            &project.support,
            CollectionLiftSupport::Rejected {
                reason: CollectionLiftRejectionReason::RequiresPhysicalPool,
                detail,
            } if detail.contains("co-migrating member of one lane")
        ));

        let gene_set =
            collection_lift_policy(source, name, CollectionSubjectKind::GeneSetResolution)
                .unwrap_or_else(|| panic!("missing gene-set gel policy for {source:?} `{name}`"));
        assert!(matches!(
            gene_set.support,
            CollectionLiftSupport::Rejected {
                reason: CollectionLiftRejectionReason::RequiresPhysicalPool,
                ..
            }
        ));
    }
}

fn mcp_tool_names() -> BTreeSet<String> {
    gentle::mcp_server::mcp_tool_list_for_capability_surface_tests()
        .as_array()
        .expect("MCP tools/list array")
        .iter()
        .map(|tool| tool["name"].as_str().expect("MCP tool name").to_string())
        .collect()
}

fn mcp_tool_command_paths() -> BTreeSet<String> {
    gentle::mcp_server::mcp_tool_list_for_capability_surface_tests()
        .as_array()
        .expect("MCP tools/list array")
        .iter()
        .flat_map(|tool| {
            tool["commandPaths"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|path| path.as_str().map(ToString::to_string))
                .collect::<Vec<_>>()
        })
        .collect()
}

fn clawbio_intent_ids() -> BTreeSet<String> {
    let intents: ClawBioIntents = serde_json::from_str(include_str!(
        "../integrations/clawbio/skills/gentle-cloning/INTENTS.json"
    ))
    .expect("parse ClawBio INTENTS.json");
    intents
        .routes
        .into_iter()
        .map(|route| route.intent_id)
        .collect()
}

fn open_gap_rows_from_matrix() -> BTreeSet<(String, String, String)> {
    let markdown = gentle_protocol::render_gui_cli_mcp_parity_matrix_markdown();
    let section = markdown
        .split("## Open Gaps")
        .nth(1)
        .expect("open gaps section");
    section
        .lines()
        .filter(|line| line.starts_with('|') && !line.contains("---") && !line.contains("Adapter"))
        .filter_map(|line| {
            let cells = line
                .trim_matches('|')
                .split('|')
                .map(|cell| cell.trim().to_string())
                .collect::<Vec<_>>();
            (cells.len() >= 3 && cells[0] != "_None_")
                .then(|| (cells[0].clone(), cells[1].clone(), cells[2].clone()))
        })
        .collect()
}

#[test]
fn registry_surfacing_covers_all_parity_adapters() {
    for descriptor in capability_registry() {
        for adapter in capability_parity_adapters() {
            let surfacing = descriptor.surfacing_for_adapter(*adapter);
            if surfacing == AdapterSurfacing::NotApplicable {
                let justification = descriptor
                    .surfacing_justifications
                    .get(adapter.as_str())
                    .unwrap_or_else(|| {
                        panic!(
                            "missing not-applicable justification for `{}` on {:?}",
                            descriptor.name, adapter
                        )
                    });
                assert!(
                    !justification.trim().is_empty(),
                    "empty not-applicable justification for `{}` on {:?}",
                    descriptor.name,
                    adapter
                );
                if descriptor.source == CapabilitySource::GlossaryCommand
                    && !descriptor.engine_operations.is_empty()
                {
                    assert!(
                        !justification.contains("does not declare"),
                        "engine-backed n/a for `{}` on {:?} must use a curated reason, not an auto-generated absence note",
                        descriptor.name,
                        adapter
                    );
                }
            }
        }
    }

    for (source, name) in [
        (CapabilitySource::EngineOperation, "FindRestrictionSites"),
        (
            CapabilitySource::GlossaryCommand,
            "features restriction-scan",
        ),
        (
            CapabilitySource::GlossaryCommand,
            "collections run restriction-scan",
        ),
    ] {
        for subject_kind in [
            CollectionSubjectKind::GeneSetResolution,
            CollectionSubjectKind::ProjectSequences,
        ] {
            let policy = collection_lift_policy(source, name, subject_kind).unwrap_or_else(|| {
                panic!("missing collection restriction-scan policy for {source:?} `{name}`")
            });
            assert!(matches!(
                policy.support,
                CollectionLiftSupport::Supported {
                    mode: CollectionLiftingMode::Map,
                    ..
                }
            ));
            assert_eq!(
                policy.context_requirement,
                CollectionContextRequirement::ContextAgnostic
            );
        }
    }

    for (source, name) in [
        (CapabilitySource::EngineOperation, "ScanTfbsHits"),
        (CapabilitySource::GlossaryCommand, "features tfbs-scan"),
        (
            CapabilitySource::GlossaryCommand,
            "collections run tfbs-scan",
        ),
    ] {
        for subject_kind in [
            CollectionSubjectKind::GeneSetResolution,
            CollectionSubjectKind::ProjectSequences,
        ] {
            let policy = collection_lift_policy(source, name, subject_kind).unwrap_or_else(|| {
                panic!("missing collection TFBS-scan policy for {source:?} `{name}`")
            });
            assert!(matches!(
                policy.support,
                CollectionLiftSupport::Supported {
                    mode: CollectionLiftingMode::Map,
                    ..
                }
            ));
            assert_eq!(
                policy.context_requirement,
                CollectionContextRequirement::ContextAgnostic
            );
        }
    }

    for (source, name) in [
        (CapabilitySource::EngineOperation, "Digest"),
        (CapabilitySource::GlossaryCommand, "digest"),
        (CapabilitySource::GlossaryCommand, "collections run digest"),
    ] {
        for subject_kind in [
            CollectionSubjectKind::GeneSetResolution,
            CollectionSubjectKind::ProjectSequences,
        ] {
            let policy = collection_lift_policy(source, name, subject_kind).unwrap_or_else(|| {
                panic!("missing collection digest policy for {source:?} `{name}`")
            });
            assert!(matches!(
                policy.support,
                CollectionLiftSupport::Supported {
                    mode: CollectionLiftingMode::Map,
                    ..
                }
            ));
            assert_eq!(
                policy.context_requirement,
                CollectionContextRequirement::ContextAgnostic
            );
        }
        for subject_kind in [
            CollectionSubjectKind::Container,
            CollectionSubjectKind::Arrangement,
        ] {
            let policy = collection_lift_policy(source, name, subject_kind).unwrap_or_else(|| {
                panic!("missing rejected collection digest policy for {source:?} `{name}`")
            });
            assert!(matches!(
                policy.support,
                CollectionLiftSupport::Rejected {
                    reason: gentle_protocol::CollectionLiftRejectionReason::UnsupportedSubjectKind,
                    ..
                }
            ));
        }
    }
}

#[test]
fn primers_preflight_readers_are_discoverable_without_duplicate_operations() {
    let command = capability_registry()
        .iter()
        .find(|row| {
            row.source == CapabilitySource::GlossaryCommand && row.name == "primers preflight"
        })
        .unwrap();
    assert!(command.engine_operations.is_empty());
    assert_eq!(command.gui, AdapterSurfacing::ShellPassthrough);
    for adapter in [
        CapabilityAdapter::Cli,
        CapabilityAdapter::Mcp,
        CapabilityAdapter::Js,
        CapabilityAdapter::Lua,
    ] {
        assert_eq!(
            command.surfacing_for_adapter(adapter),
            AdapterSurfacing::Prominent
        );
    }
    let tools = gentle::mcp_server::mcp_tool_list_for_capability_surface_tests();
    let tool = tools
        .as_array()
        .unwrap()
        .iter()
        .find(|tool| tool["name"] == "primers_preflight")
        .unwrap();
    assert_eq!(
        tool["commandPaths"],
        serde_json::json!(["primers preflight"])
    );
    assert_eq!(tool["mutating"], false);
    assert_eq!(tool["inputSchema"]["additionalProperties"], false);
}

#[test]
fn arrays_parser_subcommands_are_glossary_paths_or_explicitly_allowlisted() {
    let glossary_paths = glossary_commands()
        .into_iter()
        .map(|command| command.path)
        .collect::<BTreeSet<_>>();
    let parser_paths = canonical_arrays_subcommand_paths_from_parser();
    let allowlisted = UNDOCUMENTED_ARRAYS_SUBCOMMANDS
        .iter()
        .chain(PREEXISTING_UNDOCUMENTED_ARRAYS_SUBCOMMANDS.iter())
        .map(|entry| {
            assert!(
                entry.path.starts_with("arrays "),
                "undocumented arrays subcommand `{}` must include the full arrays path",
                entry.path
            );
            assert!(
                !entry.reason.trim().is_empty(),
                "undocumented arrays subcommand `{}` must carry a tracking reason",
                entry.path
            );
            entry.path.to_string()
        })
        .collect::<BTreeSet<_>>();
    assert_eq!(
        UNDOCUMENTED_ARRAYS_SUBCOMMANDS.len(),
        1,
        "Unit 5 should leave only the deferred interpretation command in the Unit 4 arrays allowlist"
    );
    assert_eq!(
        allowlisted.len(),
        UNDOCUMENTED_ARRAYS_SUBCOMMANDS.len() + PREEXISTING_UNDOCUMENTED_ARRAYS_SUBCOMMANDS.len(),
        "undocumented arrays subcommand allowlist must not contain duplicate paths"
    );

    assert!(
        parser_paths.contains("arrays probe-regions"),
        "source scanner should find canonical arrays parser arms"
    );
    let undocumented = parser_paths
        .difference(&glossary_paths)
        .cloned()
        .collect::<BTreeSet<_>>();
    assert_eq!(
        undocumented, allowlisted,
        "arrays parser subcommands must either be docs/glossary.json paths or have an explicit tracking reason"
    );
}

#[test]
fn not_applicable_cells_have_curated_override_entries() {
    let overrides = parity_matrix_overrides();
    for descriptor in capability_registry() {
        for adapter in capability_parity_adapters() {
            if descriptor.surfacing_for_adapter(*adapter) != AdapterSurfacing::NotApplicable {
                continue;
            }
            let override_reason =
                override_reason(&overrides, descriptor.source, &descriptor.name, *adapter)
                    .unwrap_or_else(|| {
                        panic!(
                            "not-applicable cell `{}` on {:?} must have a parity override",
                            descriptor.name, adapter
                        )
                    });
            assert!(
                !override_reason.trim().is_empty(),
                "not-applicable override for `{}` on {:?} must have a reason",
                descriptor.name,
                adapter
            );
            let justification = descriptor
                .surfacing_justifications
                .get(adapter.as_str())
                .unwrap_or_else(|| {
                    panic!(
                        "missing not-applicable justification for `{}` on {:?}",
                        descriptor.name, adapter
                    )
                });
            assert_eq!(
                justification, override_reason,
                "not-applicable justification for `{}` on {:?} must come from the override table",
                descriptor.name, adapter
            );
        }
    }
}

#[test]
fn parity_overrides_do_not_demote_prominent_or_shell_routes() {
    let commands = glossary_commands();
    let interfaces_by_path = interfaces_by_path(&commands);
    let mcp_command_paths = mcp_tool_command_paths();
    let overrides = parity_matrix_overrides();

    for entry in &overrides {
        assert_eq!(
            entry.surfacing,
            AdapterSurfacing::NotApplicable,
            "only explicit not-applicable overrides are supported"
        );
        assert!(
            !entry.reason.trim().is_empty(),
            "override for {:?} `{}` on {:?} must have a reason",
            entry.source,
            entry.name,
            entry.adapter
        );
        match entry.source {
            CapabilitySource::GlossaryCommand => {
                let matching = commands
                    .iter()
                    .filter(|command| entry.name == "*" || command.path == entry.name)
                    .collect::<Vec<_>>();
                assert!(
                    !matching.is_empty(),
                    "glossary override references unknown command `{}`",
                    entry.name
                );
                for command in matching {
                    let default = expected_surfacing_without_overrides(
                        command,
                        entry.adapter,
                        &interfaces_by_path,
                        &mcp_command_paths,
                    );
                    assert!(
                        !default.is_reachable(),
                        "override for glossary command `{}` on {:?} would demote {:?}",
                        command.path,
                        entry.adapter,
                        default
                    );
                }
            }
            CapabilitySource::EngineOperation => {
                let matching = gentle_protocol::public_engine_operation_names()
                    .iter()
                    .filter(|name| entry.name == "*" || **name == entry.name.as_str())
                    .collect::<Vec<_>>();
                assert!(
                    !matching.is_empty(),
                    "engine override references unknown operation `{}`",
                    entry.name
                );
                let default = match entry.adapter {
                    CapabilityAdapter::Clawbio => AdapterSurfacing::NotApplicable,
                    CapabilityAdapter::Gui
                    | CapabilityAdapter::Cli
                    | CapabilityAdapter::Mcp
                    | CapabilityAdapter::Js
                    | CapabilityAdapter::Lua => AdapterSurfacing::ShellPassthrough,
                };
                assert!(
                    !default.is_reachable(),
                    "override for engine operation `{}` on {:?} would demote {:?}",
                    entry.name,
                    entry.adapter,
                    default
                );
            }
            CapabilitySource::McpTool => {
                let matching = capability_registry()
                    .iter()
                    .filter(|descriptor| {
                        descriptor.source == CapabilitySource::McpTool
                            && (entry.name == "*" || descriptor.name == entry.name)
                    })
                    .collect::<Vec<_>>();
                assert!(
                    !matching.is_empty(),
                    "MCP tool override references unknown tool `{}`",
                    entry.name
                );
                let default = match entry.adapter {
                    CapabilityAdapter::Mcp => AdapterSurfacing::Prominent,
                    CapabilityAdapter::Gui
                    | CapabilityAdapter::Cli
                    | CapabilityAdapter::Js
                    | CapabilityAdapter::Lua
                    | CapabilityAdapter::Clawbio => AdapterSurfacing::NotApplicable,
                };
                assert!(
                    !default.is_reachable(),
                    "override for MCP tool `{}` on {:?} would demote {:?}",
                    entry.name,
                    entry.adapter,
                    default
                );
            }
        }
    }
}

#[test]
fn gap_rows_are_listed_in_open_gap_section() {
    let open_gap_rows = open_gap_rows_from_matrix();
    let mut gap_count = 0usize;
    for descriptor in capability_registry() {
        for adapter in capability_parity_adapters() {
            if descriptor.surfacing_for_adapter(*adapter) != AdapterSurfacing::Gap {
                continue;
            }
            gap_count += 1;
            assert_eq!(
                descriptor.source,
                CapabilitySource::GlossaryCommand,
                "only glossary adapter routes should appear as open gaps"
            );
            let row = (
                adapter.label().to_string(),
                descriptor.name.clone(),
                descriptor.source.as_str().to_string(),
            );
            assert!(
                open_gap_rows.contains(&row),
                "gap `{}` on {:?} must be listed in ## Open Gaps",
                descriptor.name,
                adapter
            );
            assert!(
                descriptor
                    .surfacing_justifications
                    .get(adapter.as_str())
                    .is_none(),
                "gap `{}` on {:?} must not carry a not-applicable justification",
                descriptor.name,
                adapter
            );
        }
    }
    assert!(
        gap_count > 0,
        "credible parity matrix should surface current adapter gaps"
    );
}

#[test]
fn registry_for_adapter_includes_every_reachable_projection() {
    for adapter in capability_parity_adapters() {
        let projected = gentle_protocol::capability_registry_for_adapter(*adapter)
            .into_iter()
            .map(|descriptor| (descriptor.source.as_str().to_string(), descriptor.name))
            .collect::<BTreeSet<_>>();
        let expected = capability_registry()
            .iter()
            .filter(|descriptor| descriptor.is_reachable_from_adapter(*adapter))
            .map(|descriptor| {
                (
                    descriptor.source.as_str().to_string(),
                    descriptor.name.clone(),
                )
            })
            .collect::<BTreeSet<_>>();
        assert_eq!(
            projected, expected,
            "adapter projection mismatch for {:?}",
            adapter
        );
    }
}

#[test]
fn glossary_commands_have_matching_registry_entries() {
    let commands = glossary_commands();
    let interfaces_by_path = interfaces_by_path(&commands);
    let mcp_command_paths = mcp_tool_command_paths();
    let overrides = parity_matrix_overrides();
    let registry = capability_registry();

    for command in &commands {
        let descriptor = command_descriptor(
            registry,
            command,
            &interfaces_by_path,
            &mcp_command_paths,
            &overrides,
        );
        let primary = commands
            .iter()
            .find(|entry| entry.path == command.path)
            .unwrap();
        assert_eq!(
            descriptor.description, primary.summary,
            "registry description must retain the primary glossary prose for `{}`",
            command.path
        );
        assert_eq!(
            descriptor
                .interfaces
                .iter()
                .cloned()
                .collect::<BTreeSet<_>>(),
            interfaces_by_path[&command.path]
        );
        for adapter in capability_parity_adapters() {
            assert_eq!(
                descriptor.surfacing_for_adapter(*adapter),
                expected_surfacing(
                    command,
                    *adapter,
                    &interfaces_by_path,
                    &mcp_command_paths,
                    &overrides,
                ),
                "surfacing mismatch for `{}` on {:?}",
                command.path,
                adapter
            );
        }
    }
}

#[test]
fn glossary_readiness_optional_arguments_match_shared_parser() {
    for command in [
        "introspect readiness",
        "introspect readiness --seq-id synthetic --readiness unknown --ui-host false",
        "introspect readiness CreateSequenceFromText --arg SEQ_ID=synthetic --seq-id synthetic --readiness ready --ui-host false",
    ] {
        assert!(
            gentle::engine_shell::parse_shell_line(command).is_ok(),
            "{command}"
        );
    }
    assert!(
        gentle::engine_shell::parse_shell_line("introspect readiness --readiness invented")
            .is_err()
    );
}

#[test]
fn protein_expression_handoff_named_scripting_bindings_preserve_canonical_usage() {
    let command = capability_registry()
        .iter()
        .find(|row| {
            row.source == CapabilitySource::GlossaryCommand
                && row.name == "planning protein-expression-handoff"
        })
        .unwrap();
    assert_eq!(command.mutating, CapabilityMutation::ReadOnly);
    assert!(command.engine_operations.is_empty());
    for adapter in [CapabilityAdapter::Js, CapabilityAdapter::Lua] {
        assert_eq!(
            command.surfacing_for_adapter(adapter),
            AdapterSurfacing::Prominent
        );
        assert_eq!(
            command.input_schema["x-gentle-usage-by-interface"][adapter.as_str()],
            "protein_expression_handoff(project, [options])"
        );
    }
    assert_eq!(
        command.surfacing_for_adapter(CapabilityAdapter::Cli),
        AdapterSurfacing::ShellPassthrough
    );
    assert_eq!(
        command.surfacing_for_adapter(CapabilityAdapter::Mcp),
        AdapterSurfacing::Prominent
    );
    assert_eq!(
        command.input_schema["x-gentle-usage-by-interface"]["cli-shell"],
        "planning protein-expression-handoff [--seq-id SEQ_ID] [--objective JSON_OR_@FILE] [--requirements JSON_OR_@FILE] [--provider PROVIDER] [--profile-scope effective] [--format json|text]"
    );
    assert!(
        command
            .aliases
            .iter()
            .any(|alias| alias == "planning protein_expression_handoff")
    );
}

#[test]
fn registry_and_parity_matrix_use_unique_keys_and_counts() {
    let registry = capability_registry();
    let mut keys = BTreeSet::new();
    for descriptor in registry {
        assert!(
            keys.insert((descriptor.source, &descriptor.name)),
            "duplicate capability {:?}/{}",
            descriptor.source,
            descriptor.name
        );
    }
    let matrix = gentle_protocol::render_gui_cli_mcp_parity_matrix_markdown();
    let mut rows = BTreeSet::new();
    let mut gaps = BTreeSet::new();
    let mut section = "";
    for line in matrix.lines() {
        if line.starts_with("## ") {
            section = line;
        }
        let cells = line.split('|').map(str::trim).collect::<Vec<_>>();
        if cells.len() >= 10
            && matches!(
                cells[2],
                "glossary-command" | "engine-operation" | "mcp-tool"
            )
        {
            assert!(
                rows.insert((cells[2], cells[1])),
                "duplicate matrix row: {line}"
            );
        }
        if section == "## Open Gaps"
            && cells.len() >= 6
            && matches!(
                cells[3],
                "glossary-command" | "engine-operation" | "mcp-tool"
            )
        {
            assert!(
                gaps.insert((cells[1], cells[2], cells[3])),
                "duplicate gap: {line}"
            );
        }
    }
    assert_eq!(rows.len(), registry.len());
    for adapter in capability_parity_adapters() {
        let count = |kind| {
            registry
                .iter()
                .filter(|row| row.surfacing_for_adapter(*adapter) == kind)
                .count()
        };
        assert!(matrix.lines().any(|line| line
            == format!(
                "| {} | {} | {} | {} |",
                adapter.label(),
                count(AdapterSurfacing::Prominent),
                count(AdapterSurfacing::ShellPassthrough),
                count(AdapterSurfacing::Gap)
            )));
        assert_eq!(
            gaps.iter().filter(|row| row.0 == adapter.label()).count(),
            count(AdapterSurfacing::Gap)
        );
    }
}

#[test]
fn engine_operations_are_reachable_on_shell_route_adapters() {
    for descriptor in capability_registry()
        .iter()
        .filter(|descriptor| descriptor.source == CapabilitySource::EngineOperation)
    {
        for adapter in [
            CapabilityAdapter::Gui,
            CapabilityAdapter::Cli,
            CapabilityAdapter::Mcp,
            CapabilityAdapter::Js,
            CapabilityAdapter::Lua,
        ] {
            assert_eq!(
                descriptor.surfacing_for_adapter(adapter),
                AdapterSurfacing::ShellPassthrough,
                "engine operation `{}` must remain shell-reachable on {:?}",
                descriptor.name,
                adapter
            );
        }
    }
}

#[test]
fn cdna_comparison_mcp_family_path_preserves_read_only_operation() {
    assert_file_model_path(
        "rna-reads allele-hash-screen --compare-cdna",
        "CompareCdnaAlleles",
    );
}

#[test]
fn coding_models_mcp_path_preserves_read_only_operation() {
    assert_file_model_path(
        "rna-reads coding-models-derive",
        "DeriveCodingTranscriptModels",
    );
}

#[test]
fn cdna_interpretation_mcp_family_path_preserves_read_only_operation() {
    assert_file_model_path(
        "rna-reads allele-hash-screen --interpret-cdna",
        "InterpretCdnaAlleles",
    );
}

fn assert_file_model_path(path: &str, op: &str) {
    let command = capability_registry()
        .iter()
        .find(|c| c.source == CapabilitySource::GlossaryCommand && c.name == path)
        .unwrap();
    assert_eq!(command.engine_operations, vec![op.to_owned()]);
    assert_eq!(command.mutating, CapabilityMutation::ReadOnly);
    let operation = capability_registry()
        .iter()
        .find(|c| c.source == CapabilitySource::EngineOperation && c.name == op)
        .unwrap();
    assert_eq!(operation.mutating, CapabilityMutation::ReadOnly);
    let tools = gentle::mcp_server::mcp_tool_list_for_capability_surface_tests();
    let tool = tools
        .as_array()
        .unwrap()
        .iter()
        .find(|t| t["name"] == "op")
        .unwrap();
    assert!(
        tool["commandPaths"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| v == path)
    );
}

#[test]
fn transcript_assay_panel_multi_paths_share_registered_operations() {
    let tools = gentle::mcp_server::mcp_tool_list_for_capability_surface_tests();
    for (suffix, op) in [
        (
            "handoff",
            "PrepareTranscriptAssayPanelMultiReferenceSpecificityHandoff",
        ),
        (
            "import",
            "ImportTranscriptAssayPanelMultiReferenceSpecificity",
        ),
        (
            "show",
            "GetTranscriptAssayPanelMultiReferenceSpecificitySummary",
        ),
        (
            "list",
            "ListTranscriptAssayPanelMultiReferenceSpecificitySummaries",
        ),
    ] {
        let path = format!("primers transcript-assay-specificity-multi-{suffix}");
        let tool_name = format!("transcript_assay_specificity_multi_{suffix}");
        let command = capability_registry()
            .iter()
            .find(|c| c.source == CapabilitySource::GlossaryCommand && c.name == path)
            .unwrap();
        assert_eq!(command.engine_operations, vec![op.to_owned()]);
        let entry = capability_registry()
            .iter()
            .find(|c| c.source == CapabilitySource::EngineOperation && c.name == op)
            .unwrap();
        let expected = match suffix {
            "handoff" => CapabilityMutation::External,
            "import" => CapabilityMutation::Mutating,
            _ => CapabilityMutation::ReadOnly,
        };
        assert_eq!(entry.mutating, expected);
        assert_eq!(command.mutating, expected);
        for adapter in [
            CapabilityAdapter::Cli,
            CapabilityAdapter::Js,
            CapabilityAdapter::Lua,
        ] {
            assert_eq!(
                entry.surfacing_for_adapter(adapter),
                AdapterSurfacing::ShellPassthrough
            );
        }
        let tool = tools
            .as_array()
            .unwrap()
            .iter()
            .find(|t| t["name"].as_str() == Some(tool_name.as_str()))
            .unwrap();
        assert_eq!(tool["commandPaths"], serde_json::json!([path]));
        let confirmation = tool["inputSchema"]["required"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| v == "confirm");
        assert_eq!(confirmation, matches!(suffix, "handoff" | "import"));
    }
}

#[test]
fn transcript_assay_panel_reachability_is_locked_across_adapters() {
    let command = capability_registry()
        .iter()
        .find(|descriptor| {
            descriptor.source == CapabilitySource::GlossaryCommand
                && descriptor.name == "primers design-transcript-assay-panel"
        })
        .expect("transcript assay panel glossary command");
    assert_eq!(
        command.engine_operations,
        vec![
            "DesignTranscriptAssayPanel".to_string(),
            "DesignTranscriptAssayPanelWithFallback".to_string(),
        ]
    );
    assert_eq!(
        command.surfacing_for_adapter(CapabilityAdapter::Gui),
        AdapterSurfacing::Prominent
    );
    assert_eq!(
        command.surfacing_for_adapter(CapabilityAdapter::Cli),
        AdapterSurfacing::Prominent
    );
    for adapter in [
        CapabilityAdapter::Mcp,
        CapabilityAdapter::Js,
        CapabilityAdapter::Lua,
    ] {
        assert_eq!(
            command.surfacing_for_adapter(adapter),
            AdapterSurfacing::ShellPassthrough,
            "transcript assay panel operation must remain reachable on {adapter:?}"
        );
    }

    for operation_name in [
        "DesignTranscriptAssayPanel",
        "DesignTranscriptAssayPanelWithFallback",
    ] {
        let operation = capability_registry()
            .iter()
            .find(|descriptor| {
                descriptor.source == CapabilitySource::EngineOperation
                    && descriptor.name == operation_name
            })
            .unwrap_or_else(|| panic!("{operation_name} operation descriptor"));
        for adapter in [
            CapabilityAdapter::Cli,
            CapabilityAdapter::Mcp,
            CapabilityAdapter::Js,
            CapabilityAdapter::Lua,
        ] {
            assert_eq!(
                operation.surfacing_for_adapter(adapter),
                AdapterSurfacing::ShellPassthrough,
                "{operation_name} must remain reachable on {adapter:?}"
            );
        }
    }
}

#[test]
fn gene_set_resolve_gui_affordance_is_prominent() {
    let command = capability_registry()
        .iter()
        .find(|descriptor| {
            descriptor.source == CapabilitySource::GlossaryCommand
                && descriptor.name == "gene-sets resolve"
        })
        .expect("gene-sets resolve glossary command");
    assert_eq!(
        command.engine_operations,
        vec!["ResolveGeneSet".to_string()]
    );
    assert_eq!(
        command.surfacing_for_adapter(CapabilityAdapter::Gui),
        AdapterSurfacing::Prominent
    );
}

#[cfg(feature = "desktop-gui")]
#[test]
fn gene_set_resolve_gui_affordance_has_menu_palette_entry() {
    assert!(gui_prominent_glossary_entries().iter().any(|entry| {
        entry.glossary_path == "gene-sets resolve"
            && entry.menu_path == "Genome > Gene Set Inspector..."
            && entry.palette_title == "Gene Set Inspector"
    }));
}

#[test]
fn prominent_projections_match_user_facing_listings() {
    let mcp_tools = mcp_tool_names();
    let mcp_command_paths = mcp_tool_command_paths();
    let clawbio_intents = clawbio_intent_ids();

    for descriptor in capability_registry() {
        for adapter in capability_parity_adapters() {
            if descriptor.surfacing_for_adapter(*adapter) != AdapterSurfacing::Prominent {
                continue;
            }
            match adapter {
                CapabilityAdapter::Cli => {
                    assert_eq!(
                        descriptor.source,
                        CapabilitySource::GlossaryCommand,
                        "prominent CLI projection `{}` must come from a CLI glossary command",
                        descriptor.name
                    );
                }
                CapabilityAdapter::Mcp => {
                    if descriptor.source == CapabilitySource::McpTool {
                        assert!(
                            mcp_tools.contains(&descriptor.name),
                            "prominent MCP tool `{}` is absent from tools/list",
                            descriptor.name
                        );
                    } else if descriptor.source == CapabilitySource::GlossaryCommand {
                        assert!(
                            mcp_command_paths.contains(&descriptor.name),
                            "prominent MCP glossary command `{}` is absent from tools/list commandPaths",
                            descriptor.name
                        );
                    }
                }
                CapabilityAdapter::Clawbio => {
                    assert!(
                        clawbio_intents.contains(&descriptor.name),
                        "prominent ClawBio projection `{}` is absent from INTENTS.json",
                        descriptor.name
                    );
                }
                CapabilityAdapter::Gui => {
                    assert_eq!(
                        descriptor.source,
                        CapabilitySource::GlossaryCommand,
                        "prominent GUI projection `{}` must come from a GUI glossary command",
                        descriptor.name
                    );
                }
                CapabilityAdapter::Js | CapabilityAdapter::Lua => {}
            }
        }
    }
}

#[cfg(feature = "desktop-gui")]
#[test]
fn gui_prominent_projections_match_menu_palette_oracle() {
    let gui_prominent_paths = gui_prominent_glossary_entries()
        .iter()
        .map(|entry| entry.glossary_path)
        .collect::<BTreeSet<_>>();

    for descriptor in capability_registry() {
        if descriptor.surfacing_for_adapter(CapabilityAdapter::Gui) != AdapterSurfacing::Prominent {
            continue;
        }
        assert!(
            gui_prominent_paths.contains(descriptor.name.as_str()),
            "prominent GUI glossary command `{}` is absent from the GUI menu/palette oracle",
            descriptor.name
        );
    }

    for entry in gui_prominent_glossary_entries() {
        let descriptor = capability_registry()
            .iter()
            .find(|descriptor| {
                descriptor.source == CapabilitySource::GlossaryCommand
                    && descriptor.name == entry.glossary_path
            })
            .unwrap_or_else(|| {
                panic!(
                    "GUI menu/palette oracle references missing glossary command `{}`",
                    entry.glossary_path
                )
            });
        assert_eq!(
            descriptor.surfacing_for_adapter(CapabilityAdapter::Gui),
            AdapterSurfacing::Prominent,
            "GUI oracle command `{}` must project as GUI prominent",
            entry.glossary_path
        );
    }
}

#[test]
fn mcp_tools_list_has_no_unregistered_prominent_tools() {
    let registered = capability_registry()
        .iter()
        .filter(|descriptor| {
            descriptor.source == CapabilitySource::McpTool
                && descriptor.surfacing_for_adapter(CapabilityAdapter::Mcp)
                    == AdapterSurfacing::Prominent
        })
        .map(|descriptor| descriptor.name.clone())
        .collect::<BTreeSet<_>>();
    assert_eq!(mcp_tool_names(), registered);
}

// Read the wire tags independently of the registry. A missing registry row also
// removes the descriptor's registry.source, so filtering on that would miss it.
fn operation_wire_tags() -> &'static [&'static str] {
    struct Tags(&'static [&'static str]);
    impl<'de> serde::Deserializer<'de> for &mut Tags {
        type Error = serde::de::value::Error;

        fn deserialize_enum<V: serde::de::Visitor<'de>>(
            self,
            _: &'static str,
            variants: &'static [&'static str],
            _: V,
        ) -> Result<V::Value, Self::Error> {
            self.0 = variants;
            Err(serde::de::Error::custom("only collecting operation tags"))
        }

        fn deserialize_any<V: serde::de::Visitor<'de>>(
            self,
            _: V,
        ) -> Result<V::Value, Self::Error> {
            panic!("expected an externally tagged Operation enum")
        }

        serde::forward_to_deserialize_any! {
            bool i8 i16 i32 i64 i128 u8 u16 u32 u64 u128 f32 f64 char str string
            bytes byte_buf option unit unit_struct newtype_struct seq tuple
            tuple_struct map struct identifier ignored_any
        }
    }

    let mut tags = Tags(&[]);
    let _ = gentle::engine::Operation::deserialize(&mut tags);
    assert!(!tags.0.is_empty(), "expected Operation wire tags");
    tags.0
}

#[test]
fn shell_annotated_operation_variants_are_in_the_public_engine_registry() {
    use gentle::engine_shell::{execute_shell_command, parse_shell_line};

    let command = parse_shell_line("introspect capabilities --kind operation").unwrap();
    let result = execute_shell_command(&mut GentleEngine::default(), &command).unwrap();
    let tags = operation_wire_tags();
    let annotated = result.output["capabilities"]
        .as_array()
        .expect("shell capability descriptors")
        .iter()
        .filter(|row| row["annotation_status"] == "fact_annotated")
        .map(|row| row["id"].as_str().expect("descriptor id"))
        .filter(|id| tags.contains(id))
        .collect::<BTreeSet<_>>();
    assert!(
        !annotated.is_empty(),
        "no shell-annotated operations inspected"
    );
    let public = gentle_protocol::public_engine_operation_names();
    let missing: Vec<_> = annotated
        .into_iter()
        .filter(|id| !public.contains(id))
        .collect();
    assert!(
        missing.is_empty(),
        "missing public operation names: {missing:?}"
    );
}

#[test]
fn engine_capabilities_project_protocol_registry() {
    let capabilities = GentleEngine::capabilities();
    let expected_operations = gentle_protocol::public_engine_operation_names()
        .iter()
        .map(|name| (*name).to_string())
        .collect::<Vec<_>>();
    assert_eq!(capabilities.supported_operations, expected_operations);
    assert_eq!(capabilities.capability_registry, capability_registry());
}

#[test]
fn cli_capabilities_reads_protocol_registry() {
    let output = Command::new(env!("CARGO_BIN_EXE_gentle_cli"))
        .arg("capabilities")
        .output()
        .expect("run gentle_cli capabilities");
    assert!(
        output.status.success(),
        "gentle_cli capabilities failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let payload: Value = serde_json::from_slice(&output.stdout).expect("capabilities JSON");
    assert_eq!(payload["protocol_version"].as_str(), Some("v1"));
    assert_eq!(
        payload["capability_registry"]
            .as_array()
            .expect("capability registry array")
            .len(),
        capability_registry().len()
    );
}

#[test]
fn shell_alias_registry_resolves_to_known_capabilities_and_parity_policy() {
    let registry = capability_registry();
    let known_names = registry
        .iter()
        .map(|descriptor| descriptor.name.as_str())
        .collect::<BTreeSet<_>>();
    let known_operations = registry
        .iter()
        .flat_map(|descriptor| descriptor.engine_operations.iter().map(String::as_str))
        .collect::<BTreeSet<_>>();
    let aliases = shell_alias_registry();
    assert!(
        aliases.iter().any(|alias| alias.alias == "/fetch ensembl"),
        "alias registry should include agent-natural Ensembl fetch alias"
    );
    for expected in ["/history", "/undo", "/redo"] {
        assert!(
            aliases.iter().any(|alias| alias.alias == expected),
            "alias registry should include history alias `{expected}`"
        );
    }
    for alias in aliases {
        assert!(
            !alias.surface_form.trim().is_empty(),
            "alias `{}` needs a surface form",
            alias.alias
        );
        assert!(
            !alias.canonical_command.trim().is_empty(),
            "alias `{}` needs a canonical command",
            alias.alias
        );
        assert_eq!(
            alias.surfacing_for_adapter(CapabilityAdapter::Gui),
            AdapterSurfacing::Prominent,
            "alias `{}` should be prominent in the Agent Assistant GUI surface",
            alias.alias
        );
        assert_eq!(
            alias.surfacing_for_adapter(CapabilityAdapter::Cli),
            AdapterSurfacing::ShellPassthrough,
            "alias `{}` should remain shell-pass-through on CLI",
            alias.alias
        );
        assert_eq!(
            alias.surfacing_for_adapter(CapabilityAdapter::Mcp),
            AdapterSurfacing::ShellPassthrough,
            "alias `{}` should remain shell-pass-through on MCP",
            alias.alias
        );
        for adapter in [
            CapabilityAdapter::Js,
            CapabilityAdapter::Lua,
            CapabilityAdapter::Clawbio,
        ] {
            assert_eq!(
                alias.surfacing_for_adapter(adapter),
                AdapterSurfacing::NotApplicable,
                "alias `{}` should not be projected onto {:?}",
                alias.alias,
                adapter
            );
        }
        for capability in &alias.capability_names {
            assert!(
                known_names.contains(capability.as_str()),
                "alias `{}` references unknown capability `{}`",
                alias.alias,
                capability
            );
        }
        for operation in &alias.engine_operations {
            assert!(
                known_operations.contains(operation.as_str()),
                "alias `{}` references unknown engine operation `{}`",
                alias.alias,
                operation
            );
        }
    }
}

#[test]
fn shell_alias_registry_mutation_tags_match_contract() {
    let mutation_by_alias = shell_alias_registry()
        .iter()
        .map(|alias| (alias.alias.as_str(), alias.mutating))
        .collect::<BTreeMap<_, _>>();
    assert_eq!(
        mutation_by_alias.get("/help"),
        Some(&CapabilityMutation::ReadOnly)
    );
    assert_eq!(
        mutation_by_alias.get("/list"),
        Some(&CapabilityMutation::ReadOnly)
    );
    assert_eq!(
        mutation_by_alias.get("/history"),
        Some(&CapabilityMutation::ReadOnly)
    );
    for alias in [
        "/undo",
        "/redo",
        "/open",
        "/import",
        "/open file",
        "/import file",
        "/paste sequence",
    ] {
        assert_eq!(
            mutation_by_alias.get(alias),
            Some(&CapabilityMutation::Mutating),
            "`{alias}` should require mutating confirmation policy"
        );
    }
    for alias in [
        "/fetch genbank",
        "/fetch ncbi",
        "/fetch uniprot",
        "/fetch ensembl",
        "/fetch ensembl-gene",
        "/fetch ensembl-protein",
        "/fetch ensembl-region",
        "/fetch dbsnp",
    ] {
        assert_eq!(
            mutation_by_alias.get(alias),
            Some(&CapabilityMutation::External),
            "`{alias}` should require explicit external/network policy"
        );
    }
}
