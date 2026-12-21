//! Project map filters and portable name lists, never inputs to an enzyme analysis.

use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RestrictionDisplaySet {
    pub name: String,
    pub enzymes: Vec<String>,
}

/// Exchange only the definitions, not the sender's active selection or analysis defaults.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RestrictionDisplayLibrary {
    pub schema: String,
    pub sets: Vec<RestrictionDisplaySet>,
}

impl RestrictionDisplayLibrary {
    pub const SCHEMA: &'static str = "gentle.restriction_display_sets.v1";
}

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum RestrictionDisplayChoice {
    #[default]
    Inherit,
    Named {
        name: String,
    },
    Custom {
        enzymes: Vec<String>,
    },
}

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RestrictionDisplaySets {
    pub sets: Vec<RestrictionDisplaySet>,
    pub selection: RestrictionDisplayChoice,
}

impl RestrictionDisplaySets {
    pub fn is_default(&self) -> bool {
        self.sets.is_empty() && matches!(self.selection, RestrictionDisplayChoice::Inherit)
    }

    pub fn named(&self, name: &str) -> Option<&RestrictionDisplaySet> {
        self.sets
            .iter()
            .find(|set| set.name.eq_ignore_ascii_case(name.trim()))
    }

    pub fn library(&self) -> RestrictionDisplayLibrary {
        RestrictionDisplayLibrary {
            schema: RestrictionDisplayLibrary::SCHEMA.into(),
            sets: self.sets.clone(),
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "action", rename_all = "snake_case", deny_unknown_fields)]
pub enum RestrictionDisplayRequest {
    List,
    Create {
        name: String,
        enzymes: Vec<String>,
    },
    Edit {
        name: String,
        #[serde(default)]
        rename: Option<String>,
        #[serde(default)]
        enzymes: Option<Vec<String>>,
    },
    Delete {
        name: String,
    },
    Select {
        name: String,
    },
    Custom {
        enzymes: Vec<String>,
    },
    Reset,
    Import {
        path: String,
    },
    Merge {
        library: RestrictionDisplayLibrary,
    },
    Export {
        path: String,
    },
}

impl RestrictionDisplayRequest {
    pub fn mutates_project(&self) -> bool {
        !matches!(self, Self::List | Self::Export { .. })
    }
}
