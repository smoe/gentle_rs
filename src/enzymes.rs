//! Restriction-enzyme catalog loading and convenience selection helpers.

use crate::{
    protease::{Protease, normalize_protease_name_token},
    restriction_enzyme::RestrictionEnzyme,
};
use anyhow::{Result, anyhow};
use std::{fs, io::ErrorKind, path::Path};

const RUNTIME_REBASE_PATH: &str = "data/resources/rebase.enzymes.json";
const BUILTIN_ENZYMES_JSON: &str = include_str!("../assets/enzymes.json");
const DEFAULT_PREFERRED_RESTRICTION_ENZYME_NAMES: &[&str] = &[
    "EcoRI", "SacI", "KpnI", "SmaI", "BamHI", "XbaI", "SalI", "PstI", "SphI", "HindIII",
];
const GOLDEN_GATE_TYPE_IIS_RESTRICTION_ENZYME_NAMES: &[&str] = &[
    "BsaI", "Eco31I", "Eco31", "BsmBI", "Esp3I", "BbsI", "AarI", "SapI", "BtgZI", "BsmAI", "BfuAI",
];

#[allow(dead_code)]
#[derive(Clone, Debug)]
pub struct Enzymes {
    restriction_enzymes: Vec<RestrictionEnzyme>,
    proteases: Vec<Protease>,
    max_re_length: usize,
    has_nonpalindromic_restriction_enzymes: bool,
}

impl Enzymes {
    fn new(json_text: &str) -> Result<Self> {
        let mut ret = Self {
            restriction_enzymes: vec![],
            proteases: vec![],
            max_re_length: 0,
            has_nonpalindromic_restriction_enzymes: false,
        };
        let res: serde_json::Value = serde_json::from_str(json_text)?;
        let arr = res
            .as_array()
            .ok_or(anyhow!("Enzymes file is not a JSON array"))?;
        for row in arr {
            let enzyme_type = match row.get("type") {
                Some(et) => et,
                None => continue, // TODO warning?
            };
            match enzyme_type.as_str() {
                Some("restriction") => {
                    let mut re: RestrictionEnzyme =
                        match serde_json::from_str(&row.to_string()).ok() {
                            Some(re) => re,
                            None => return Err(anyhow!("Bad restriction enzyme: {row}")),
                        };
                    re.check_palimdromic();
                    ret.restriction_enzymes.push(re);
                }
                Some("protease") => {
                    let pt: Protease = match serde_json::from_str(&row.to_string()).ok() {
                        Some(pt) => pt,
                        None => return Err(anyhow!("Bad protease: {row}")),
                    };
                    ret.proteases.push(pt);
                }
                Some(other) => return Err(anyhow!("Unknown enzyme type '{other}' in {}", row)),
                None => return Err(anyhow!("Missing enzyme type for {}", row)),
            }
        }
        ret.max_re_length = ret
            .restriction_enzymes
            .iter()
            .map(|re| re.sequence.len())
            .max()
            .unwrap_or(0);
        ret.has_nonpalindromic_restriction_enzymes = ret
            .restriction_enzymes
            .iter()
            .any(|re| !re.is_palindromic());
        Ok(ret)
    }

    pub fn restriction_enzymes(&self) -> &Vec<RestrictionEnzyme> {
        &self.restriction_enzymes
    }

    pub fn proteases(&self) -> &Vec<Protease> {
        &self.proteases
    }

    pub fn restriction_enzymes_by_name(&self, names: &[&str]) -> Vec<RestrictionEnzyme> {
        self.restriction_enzymes
            .iter()
            .filter(|re| names.contains(&re.name.as_str()))
            .cloned()
            .collect()
    }

    fn recompute_derived_fields(&mut self) {
        self.max_re_length = self
            .restriction_enzymes
            .iter()
            .map(|re| re.sequence.len())
            .max()
            .unwrap_or(0);
        self.has_nonpalindromic_restriction_enzymes = self
            .restriction_enzymes
            .iter()
            .any(|re| !re.is_palindromic());
    }
}

pub fn load_restriction_enzymes_from_json_text(json_text: &str) -> Result<Vec<RestrictionEnzyme>> {
    Ok(Enzymes::new(json_text)?.restriction_enzymes)
}

pub fn load_restriction_enzymes_from_path(path: &str) -> Result<Vec<RestrictionEnzyme>> {
    let text = fs::read_to_string(path)?;
    load_restriction_enzymes_from_json_text(&text)
}

/// Origin of one catalog read; failures never carry platform-specific text.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum RestrictionCatalogSource {
    BuiltIn,
    Runtime,
    RuntimeUnreadable,
    RuntimeInvalidJson,
    RuntimeInvalidCatalog,
    RuntimeEmpty,
}

impl RestrictionCatalogSource {
    pub(crate) fn fallback_warning(self) -> Option<String> {
        let reason = match self {
            Self::BuiltIn | Self::Runtime => return None,
            Self::RuntimeUnreadable => "could not be read",
            Self::RuntimeInvalidJson => "is not valid JSON",
            Self::RuntimeInvalidCatalog => "is not a valid enzyme catalog",
            Self::RuntimeEmpty => "contains no restriction enzymes",
        };
        Some(format!(
            "Restriction catalog: the runtime file '{RUNTIME_REBASE_PATH}' exists but {reason}; the built-in catalog was used instead"
        ))
    }
}

pub(crate) fn resolve_restriction_enzymes_at(
    path: &Path,
) -> (Vec<RestrictionEnzyme>, RestrictionCatalogSource) {
    use RestrictionCatalogSource as Source;

    // Classify the read itself: a separate existence probe can race a replacement
    // and can mistake permission errors for an absent optional file.
    let source = match fs::read_to_string(path) {
        Err(error) if error.kind() == ErrorKind::NotFound => Source::BuiltIn,
        Err(error) if error.kind() == ErrorKind::InvalidData => Source::RuntimeInvalidJson,
        Err(_) => Source::RuntimeUnreadable,
        Ok(text) if text.trim().is_empty() => Source::RuntimeEmpty,
        Ok(text) => match load_restriction_enzymes_from_json_text(&text) {
            Ok(rows) if rows.is_empty() => Source::RuntimeEmpty,
            Ok(rows) => return (rows, Source::Runtime),
            Err(error) if error.is::<serde_json::Error>() => Source::RuntimeInvalidJson,
            Err(_) => Source::RuntimeInvalidCatalog,
        },
    };
    let builtin = load_restriction_enzymes_from_json_text(BUILTIN_ENZYMES_JSON).unwrap_or_default();
    (builtin, source)
}

/// Read the optional runtime override afresh for each independent evaluation.
pub(crate) fn resolve_active_restriction_enzymes() -> (Vec<RestrictionEnzyme>, RestrictionCatalogSource) {
    resolve_restriction_enzymes_at(Path::new(RUNTIME_REBASE_PATH))
}

pub fn active_restriction_enzymes() -> Vec<RestrictionEnzyme> {
    resolve_active_restriction_enzymes().0
}

pub fn active_proteases() -> Vec<Protease> {
    let mut proteases = Enzymes::default().proteases;
    proteases.sort_by_key(|protease| {
        (
            normalize_protease_name_token(&protease.name),
            protease.name.to_ascii_lowercase(),
        )
    });
    proteases
}

pub fn default_preferred_restriction_enzyme_names() -> Vec<String> {
    DEFAULT_PREFERRED_RESTRICTION_ENZYME_NAMES
        .iter()
        .map(|name| (*name).to_string())
        .collect()
}

pub fn normalize_restriction_enzyme_name_token(raw: &str) -> String {
    raw.chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .map(|c| c.to_ascii_lowercase())
        .collect()
}

pub fn is_type_iis_capable_enzyme_name(name: &str) -> bool {
    matches!(
        normalize_restriction_enzyme_name_token(name).as_str(),
        "eco31"
            | "eco31i"
            | "bsai"
            | "bsmbi"
            | "esp3i"
            | "bbsi"
            | "aari"
            | "sapi"
            | "btgzi"
            | "bsmai"
            | "bfuai"
    )
}

pub fn golden_gate_type_iis_preferred_restriction_enzyme_names_from_catalog(
    enzymes: &[RestrictionEnzyme],
) -> Vec<String> {
    let mut lookup = std::collections::BTreeMap::new();
    for enzyme in enzymes {
        lookup.insert(
            normalize_restriction_enzyme_name_token(&enzyme.name),
            enzyme.name.clone(),
        );
    }
    let mut selected = vec![];
    for candidate in GOLDEN_GATE_TYPE_IIS_RESTRICTION_ENZYME_NAMES {
        let normalized = normalize_restriction_enzyme_name_token(candidate);
        if let Some(actual_name) = lookup.remove(&normalized) {
            selected.push(actual_name);
        }
    }
    selected
}

pub fn golden_gate_type_iis_preferred_restriction_enzyme_names() -> Vec<String> {
    let enzymes = active_restriction_enzymes();
    golden_gate_type_iis_preferred_restriction_enzyme_names_from_catalog(&enzymes)
}

impl Default for Enzymes {
    fn default() -> Self {
        let mut base = Enzymes::new(BUILTIN_ENZYMES_JSON).unwrap();
        if let Ok(text) = fs::read_to_string(RUNTIME_REBASE_PATH)
            && let Ok(custom) = Enzymes::new(&text)
            && !custom.restriction_enzymes.is_empty()
        {
            base.restriction_enzymes = custom.restriction_enzymes;
            base.recompute_derived_fields();
        }
        base
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn restriction_catalog_classifies_fallbacks_and_rereads_the_next_snapshot() {
        use RestrictionCatalogSource as Source;

        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("catalog.json");
        let (builtin, source) = resolve_restriction_enzymes_at(&file);
        assert_eq!(source, Source::BuiltIn);
        assert!(source.fallback_warning().is_none());
        assert!(!builtin.is_empty());
        // A directory cannot be read as a file, even by a privileged test user.
        assert_eq!(
            resolve_restriction_enzymes_at(dir.path()).1,
            Source::RuntimeUnreadable
        );
        for (text, expected) in [
            ("{", Source::RuntimeInvalidJson),
            ("{}", Source::RuntimeInvalidCatalog),
            ("", Source::RuntimeEmpty),
            ("[]", Source::RuntimeEmpty),
        ] {
            fs::write(&file, text).unwrap();
            let (rows, source) = resolve_restriction_enzymes_at(&file);
            assert_eq!(source, expected);
            assert_eq!(rows.len(), builtin.len());
        }
        let mut row = serde_json::to_value(&builtin[0]).unwrap();
        row["type"] = serde_json::json!("restriction");
        for name in ["fixture-one", "fixture-two"] {
            row["name"] = serde_json::json!(name);
            fs::write(&file, serde_json::to_vec(&[&row]).unwrap()).unwrap();
            let (rows, source) = resolve_restriction_enzymes_at(&file);
            assert_eq!(source, Source::Runtime);
            assert!(source.fallback_warning().is_none());
            assert_eq!(rows.len(), 1);
            assert_eq!(rows[0].name, name);
        }
    }

    #[test]
    fn test_from_json_file() {
        let enzymes = Enzymes::default();
        assert!(
            enzymes
                .restriction_enzymes
                .iter()
                .any(|e| e.name == "EcoRI")
        );
        assert!(enzymes.proteases.iter().any(|e| e.name == "Clostripain"));
    }

    #[test]
    fn golden_gate_type_iis_preset_prefers_common_catalog_names() {
        let mk = |name: &str, sequence: &str, cut: isize, overlap: isize| {
            serde_json::from_value::<RestrictionEnzyme>(serde_json::json!({
                "name": name,
                "sequence": sequence,
                "note": null,
                "cut": cut,
                "overlap": overlap
            }))
            .expect("synthetic restriction enzyme")
        };
        let enzymes = vec![
            mk("EcoRI", "GAATTC", 1, 0),
            mk("BsaI", "GGTCTC", 7, -4),
            mk("Esp3I", "CGTCTC", 7, -4),
            mk("BbsI", "GAAGAC", 8, -4),
        ];

        assert_eq!(
            golden_gate_type_iis_preferred_restriction_enzyme_names_from_catalog(&enzymes),
            vec!["BsaI".to_string(), "Esp3I".to_string(), "BbsI".to_string()]
        );
        assert!(is_type_iis_capable_enzyme_name("BsmBI"));
        assert!(is_type_iis_capable_enzyme_name("Eco31"));
        assert!(!is_type_iis_capable_enzyme_name("EcoRI"));
    }
}
