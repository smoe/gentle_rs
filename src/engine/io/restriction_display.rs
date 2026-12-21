//! Validate and exchange map-only enzyme collections; analysis defaults are never assigned here.

use super::{
    EngineError, ErrorCode, GentleEngine, RestrictionDisplayChoice as Choice,
    RestrictionDisplayLibrary as Library, RestrictionDisplayRequest as Request,
    RestrictionDisplaySet as Set, RestrictionDisplaySets as Sets, RestrictionEnzymeDisplayMode,
};
use crate::{enzymes::active_restriction_enzymes, restriction_enzyme::RestrictionEnzyme};
use std::{fs, io::Read};

const MAX_SETS: usize = 64;
const MAX_ENZYMES: usize = 128;
const MAX_BYTES: u64 = 1024 * 1024;

fn checked_name(name: &str) -> Result<String, EngineError> {
    let name = name.trim();
    if name.is_empty() || name.chars().count() > 80 || name.chars().any(char::is_control) {
        return Err(EngineError::invalid_input(
            "Set names require 1 to 80 printable characters",
        ));
    }
    Ok(name.into())
}

fn checked_enzymes(
    names: &[String],
    catalog: &[RestrictionEnzyme],
) -> Result<Vec<String>, EngineError> {
    if names.is_empty() || names.len() > MAX_ENZYMES {
        return Err(EngineError::invalid_input(
            "Choose 1 to 128 restriction enzymes",
        ));
    }
    let mut resolved = Vec::new();
    for raw in names {
        let name = raw.trim();
        let enzyme = catalog
            .iter()
            .find(|enzyme| enzyme.name.eq_ignore_ascii_case(name))
            .ok_or_else(|| {
                EngineError::invalid_input(format!(
                    "Unknown enzyme in the active REBASE catalog: '{name}'"
                ))
            })?;
        if resolved.contains(&enzyme.name) {
            return Err(EngineError::invalid_input(format!(
                "Duplicate restriction enzyme: '{name}'"
            )));
        }
        resolved.push(enzyme.name.clone());
    }
    Ok(resolved)
}

fn add(sets: &mut Sets, set: Set, catalog: &[RestrictionEnzyme]) -> Result<(), EngineError> {
    let name = checked_name(&set.name)?;
    if sets.named(&name).is_some() {
        return Err(EngineError::invalid_input(format!(
            "A display set named '{name}' already exists"
        )));
    }
    if sets.sets.len() >= MAX_SETS {
        return Err(EngineError::invalid_input(
            "At most 64 display sets per project",
        ));
    }
    sets.sets.push(Set {
        name,
        enzymes: checked_enzymes(&set.enzymes, catalog)?,
    });
    Ok(())
}

fn index(sets: &Sets, name: &str) -> Result<usize, EngineError> {
    sets.sets
        .iter()
        .position(|set| set.name.eq_ignore_ascii_case(name.trim()))
        .ok_or_else(|| {
            EngineError::invalid_input(format!("Unknown restriction display set '{name}'"))
        })
}

fn read_library(path: &str) -> Result<Library, EngineError> {
    let io = |error| EngineError::new(ErrorCode::Io, format!("Cannot read enzyme sets: {error}"));
    if !fs::metadata(path).map_err(io)?.is_file() {
        return Err(EngineError::invalid_input(
            "Expected a regular enzyme-set file",
        ));
    }
    let mut options = fs::OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.custom_flags(libc::O_NONBLOCK);
    }
    let file = options.open(path).map_err(io)?;
    if !file.metadata().map_err(io)?.is_file() {
        return Err(EngineError::invalid_input(
            "Expected a regular enzyme-set file",
        ));
    }
    let mut bytes = Vec::new();
    file.take(MAX_BYTES + 1)
        .read_to_end(&mut bytes)
        .map_err(io)?;
    if bytes.len() as u64 > MAX_BYTES {
        return Err(EngineError::invalid_input("Enzyme-set JSON exceeds 1 MiB"));
    }
    serde_json::from_slice(&bytes)
        .map_err(|error| EngineError::invalid_input(format!("Invalid enzyme-set JSON: {error}")))
}

impl GentleEngine {
    pub(super) fn restriction_display_request(
        &mut self,
        request: Request,
    ) -> Result<Sets, EngineError> {
        let display = &self.state.display;
        // Validate on a private copy, including every imported row, before publishing any change.
        let mut sets = display.restriction_display_sets.clone();
        let mut show_selected = false;
        match request {
            Request::List => return Ok(sets),
            Request::Export { path } => {
                self.json_report_destination(&path, "restriction_display_sets")?
                    .write(&sets.library())?;
                return Ok(sets);
            }
            Request::Create { name, enzymes } => add(
                &mut sets,
                Set { name, enzymes },
                &active_restriction_enzymes(),
            )?,
            Request::Edit {
                name,
                rename,
                enzymes,
            } => {
                if rename.is_none() && enzymes.is_none() {
                    return Err(EngineError::invalid_input(
                        "Specify a new name or enzymes to edit",
                    ));
                }
                let i = index(&sets, &name)?;
                let old = &sets.sets[i];
                let new_name = checked_name(rename.as_deref().unwrap_or(&old.name))?;
                if !old.name.eq_ignore_ascii_case(&new_name) && sets.named(&new_name).is_some() {
                    return Err(EngineError::invalid_input(format!(
                        "A display set named '{new_name}' already exists"
                    )));
                }
                let enzymes = checked_enzymes(
                    enzymes.as_deref().unwrap_or(&old.enzymes),
                    &active_restriction_enzymes(),
                )?;
                if matches!(&sets.selection, Choice::Named {name} if name == &old.name) {
                    sets.selection = Choice::Named {
                        name: new_name.clone(),
                    };
                }
                sets.sets[i] = Set {
                    name: new_name,
                    enzymes,
                };
            }
            Request::Delete { name } => {
                let i = index(&sets, &name)?;
                let removed = sets.sets.remove(i);
                if matches!(&sets.selection, Choice::Named {name} if name == &removed.name) {
                    sets.selection = Choice::Inherit;
                }
            }
            Request::Select { name } => {
                let set = &sets.sets[index(&sets, &name)?];
                checked_enzymes(&set.enzymes, &active_restriction_enzymes())?;
                sets.selection = Choice::Named {
                    name: set.name.clone(),
                };
                show_selected = true;
            }
            Request::Custom { enzymes } => {
                let enzymes = if enzymes.is_empty() {
                    enzymes
                } else {
                    checked_enzymes(&enzymes, &active_restriction_enzymes())?
                };
                sets.selection = Choice::Custom { enzymes };
                show_selected = true;
            }
            Request::Reset => sets.selection = Choice::Inherit,
            Request::Import { path } => {
                return self.restriction_display_request(Request::Merge {
                    library: read_library(&path)?,
                });
            }
            Request::Merge { library } => {
                if library.schema != Library::SCHEMA {
                    return Err(EngineError::invalid_input(format!(
                        "Expected {}",
                        Library::SCHEMA
                    )));
                }
                let catalog = active_restriction_enzymes();
                for set in library.sets {
                    add(&mut sets, set, &catalog)?;
                }
            }
        }
        let display = &mut self.state.display;
        display.restriction_display_sets = sets.clone();
        if show_selected {
            display.restriction_enzyme_display_mode = RestrictionEnzymeDisplayMode::PreferredOnly;
            display.show_restriction_enzymes = true;
        }
        Ok(sets)
    }
}

/// Prepare only the restriction layer of a private preview copy. Never attach it to the source.
pub(crate) fn prepare_file_map(
    dna: &mut crate::dna_sequence::DNAsequence,
    set: &Set,
) -> Result<(), EngineError> {
    let catalog = active_restriction_enzymes();
    let names = checked_enzymes(&set.enzymes, &catalog)?;
    let enzymes = catalog
        .into_iter()
        .filter(|enzyme| names.contains(&enzyme.name))
        .collect();
    dna.set_preview_restriction_enzymes(enzymes, 4096)
        .map_err(|error| EngineError::invalid_input(error.to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna_sequence::DNAsequence;
    use crate::engine::{Engine, LifecycleRequest, Operation, ProjectState, SequenceScanTarget};
    use crate::render_export::{export_circular_svg, export_linear_svg};

    fn apply(engine: &mut GentleEngine, request: Request) -> Result<Sets, EngineError> {
        let changes = request.mutates_project();
        let op = Operation::RestrictionDisplaySets {
            request: Box::new(request),
        };
        assert_eq!(
            LifecycleRequest::Operation(&op).preserves_project_content(),
            !changes
        );
        Ok(*engine.apply(op)?.restriction_display_sets.unwrap())
    }

    fn create(name: &str, enzyme: &str) -> Request {
        Request::Create {
            name: name.into(),
            enzymes: vec![enzyme.into()],
        }
    }

    #[test]
    fn restriction_display_sets_change_maps_not_default_or_explicit_analysis() {
        let mut state = ProjectState::default();
        let mut dna = DNAsequence::from_sequence("AAGAATTCAAAGGATCCAAAA").unwrap();
        *dna.restriction_enzymes_mut() = active_restriction_enzymes();
        dna.update_computed_features();
        state.sequences.insert("map".into(), dna);
        state.display.preferred_restriction_enzymes = vec!["EcoRI".into()];
        let mut engine = GentleEngine::from_state(state);
        let scan = |engine: &GentleEngine, names: &[String]| {
            engine
                .find_restriction_sites(
                    SequenceScanTarget::SeqId {
                        seq_id: "map".into(),
                        span_start_0based: None,
                        span_end_0based_exclusive: None,
                    },
                    names,
                    None,
                    true,
                    None,
                    None,
                )
                .unwrap()
        };
        let before = scan(&engine, &[]);
        assert_eq!(before.enzymes_scanned, ["EcoRI"]);
        let revision = engine.structural_revision();
        apply(&mut engine, create("  Lab set ", "bamhi")).unwrap();
        assert_eq!(engine.state().display.map_restriction_enzymes(), ["EcoRI"]);
        let sets = apply(
            &mut engine,
            Request::Select {
                name: "LAB SET".into(),
            },
        )
        .unwrap();
        assert_eq!(sets.sets[0].name, "Lab set");
        assert_eq!(engine.structural_revision(), revision);
        let display = &engine.state().display;
        assert_eq!(display.map_restriction_enzymes(), ["BamHI"]);
        assert_eq!(display.preferred_restriction_enzymes, ["EcoRI"]);
        let dna = &engine.state().sequences["map"];
        for map in [
            export_linear_svg(dna, display),
            export_circular_svg(dna, display),
        ] {
            assert!(map.contains("BamHI"));
            assert!(!map.contains("EcoRI"));
        }
        let after = scan(&engine, &[]);
        assert_eq!(after.enzymes_scanned, before.enzymes_scanned);
        assert_eq!(after.matched_site_count, before.matched_site_count);
        assert_eq!(
            serde_json::to_value(after.rows).unwrap(),
            serde_json::to_value(before.rows).unwrap()
        );
        assert_eq!(scan(&engine, &["BamHI".into()]).enzymes_scanned, ["BamHI"]);
        apply(&mut engine, Request::Custom { enzymes: vec![] }).unwrap();
        assert!(engine.state().display.map_restriction_enzymes().is_empty());
        assert_eq!(scan(&engine, &[]).enzymes_scanned, ["EcoRI"]);
        apply(&mut engine, Request::Reset).unwrap();
        assert_eq!(engine.state().display.map_restriction_enzymes(), ["EcoRI"]);
    }

    #[test]
    fn restriction_display_sets_edit_delete_undo_and_reopen() {
        let mut engine = GentleEngine::new();
        let legacy = serde_json::to_value(&engine.state().display).unwrap();
        assert!(legacy.get("restriction_display_sets").is_none());
        let restored: super::super::DisplaySettings = serde_json::from_value(legacy).unwrap();
        assert!(restored.restriction_display_sets.is_default());
        apply(&mut engine, create("Original", "EcoRI")).unwrap();
        apply(
            &mut engine,
            Request::Select {
                name: "original".into(),
            },
        )
        .unwrap();
        let edited = apply(
            &mut engine,
            Request::Edit {
                name: "Original".into(),
                rename: Some("New name".into()),
                enzymes: Some(vec!["BamHI".into()]),
            },
        )
        .unwrap();
        assert_eq!(
            edited.selection,
            Choice::Named {
                name: "New name".into()
            }
        );
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("sets project.json");
        engine.state().save_to_path(path.to_str().unwrap()).unwrap();
        let state = ProjectState::load_from_path(path.to_str().unwrap()).unwrap();
        assert_eq!(state.display.restriction_display_sets, edited);
        assert_eq!(state.display.map_restriction_enzymes(), ["BamHI"]);
        let deleted = apply(
            &mut engine,
            Request::Delete {
                name: "new name".into(),
            },
        )
        .unwrap();
        assert!(deleted.is_default());
        engine.undo_last_operation().unwrap();
        let undo = engine.undo_available();
        assert_eq!(apply(&mut engine, Request::List).unwrap(), edited);
        assert_eq!(engine.undo_available(), undo);
        assert_eq!(engine.redo_available(), 1);
        engine.redo_last_operation().unwrap();
        assert!(engine.state().display.restriction_display_sets.is_default());
    }

    #[test]
    fn restriction_display_sets_library_round_trip_is_atomic_and_selection_free() {
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("lab's display sets.json");
        let path = file.to_str().unwrap().to_string();
        let mut source = GentleEngine::new();
        apply(&mut source, create("Lab", "EcoRI")).unwrap();
        apply(&mut source, Request::Select { name: "Lab".into() }).unwrap();
        let history = source.undo_available();
        let export = Request::Export { path: path.clone() };
        let sets = apply(&mut source, export.clone()).unwrap();
        assert_eq!(source.undo_available(), history);
        let text = fs::read_to_string(&file).unwrap();
        assert_eq!(
            serde_json::from_str::<Library>(&text).unwrap(),
            sets.library()
        );
        assert!(!text.contains("selection") && !text.contains("preferred_restriction_enzymes"));
        assert!(apply(&mut source, export).is_err());
        assert_eq!(fs::read_to_string(&file).unwrap(), text);
        for ending in ["\n", "\r\n"] {
            fs::write(&file, text.replace('\n', ending)).unwrap();
            let mut dest = GentleEngine::new();
            apply(&mut dest, create("Other", "BamHI")).unwrap();
            apply(
                &mut dest,
                Request::Select {
                    name: "Other".into(),
                },
            )
            .unwrap();
            let import = Request::Import { path: path.clone() };
            let merged = apply(&mut dest, import.clone()).unwrap();
            assert_eq!(merged.sets.len(), 2);
            assert_eq!(
                merged.selection,
                Choice::Named {
                    name: "Other".into()
                }
            );
            let history = dest.undo_available();
            for bad in [
                import,
                create("lab", "EcoRI"),
                create("  ", "EcoRI"),
                create("Bad", "not-an-enzyme"),
                Request::Edit {
                    name: "Lab".into(),
                    rename: Some("other".into()),
                    enzymes: None,
                },
                Request::Create {
                    name: "Bad".into(),
                    enzymes: vec!["EcoRI".into(), "ecoRI".into()],
                },
                Request::Select {
                    name: "missing".into(),
                },
                Request::Merge {
                    library: Library {
                        schema: "unsupported".into(),
                        sets: vec![],
                    },
                },
                Request::Merge {
                    library: Library {
                        schema: Library::SCHEMA.into(),
                        sets: vec![
                            Set {
                                name: "First".into(),
                                enzymes: vec!["BamHI".into()],
                            },
                            Set {
                                name: "Second".into(),
                                enzymes: vec!["unknown".into()],
                            },
                        ],
                    },
                },
            ] {
                assert!(apply(&mut dest, bad).is_err());
                assert_eq!(dest.state().display.restriction_display_sets, merged);
                assert_eq!(dest.undo_available(), history);
            }
        }
    }

    #[test]
    fn restriction_display_sets_preview_refuses_overflow_instead_of_showing_zero() {
        let mut dna = DNAsequence::from_sequence("GAATTCGAATTC").unwrap();
        let enzyme = active_restriction_enzymes()
            .into_iter()
            .find(|e| e.name == "EcoRI")
            .unwrap();
        assert!(enzyme.get_sites(&dna, Some(1)).is_empty());
        assert!(
            dna.set_preview_restriction_enzymes(vec![enzyme.clone()], 1)
                .is_err()
        );
        dna.set_preview_restriction_enzymes(vec![enzyme], 2)
            .unwrap();
        assert_eq!(dna.restriction_enzyme_sites().len(), 2);
    }
}
