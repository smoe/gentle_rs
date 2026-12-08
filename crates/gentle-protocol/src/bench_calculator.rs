//! Unit-bearing requests and results for the project-independent bench calculator.

use serde::{Deserialize, Serialize};

/// Version of the calculator result and its echoed request.
pub const BENCH_CALCULATION_SCHEMA: &str = "gentle.bench_calculation.v1";

macro_rules! units {
    ($name:ident, $base:literal, { $($variant:ident => ($symbol:literal, $factor:expr)),+ $(,)? }) => {
        #[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
        #[doc = concat!("Units convertible to ", $base, ".")]
        pub enum $name {
            $(#[serde(rename = $symbol)] $variant),+
        }

        impl $name {
            pub const ALL: &[Self] = &[$(Self::$variant),+];

            pub const fn symbol(self) -> &'static str {
                match self { $(Self::$variant => $symbol),+ }
            }

            pub const fn factor(self) -> f64 {
                match self { $(Self::$variant => $factor),+ }
            }
        }
    };
}

units!(MassUnit, "grams", {
    Pg => ("pg", 1e-12), Ng => ("ng", 1e-9), Ug => ("ug", 1e-6),
    Mg => ("mg", 1e-3), G => ("g", 1.0),
});
units!(AmountUnit, "moles", {
    Fmol => ("fmol", 1e-15), Pmol => ("pmol", 1e-12), Nmol => ("nmol", 1e-9),
    Umol => ("umol", 1e-6), Mmol => ("mmol", 1e-3), Mol => ("mol", 1.0),
});
units!(VolumeUnit, "litres", {
    Nl => ("nL", 1e-9), Ul => ("uL", 1e-6), Ml => ("mL", 1e-3), L => ("L", 1.0),
});
units!(MolarityUnit, "moles per litre", {
    Pm => ("pM", 1e-12), Nm => ("nM", 1e-9), Um => ("uM", 1e-6),
    Mm => ("mM", 1e-3), M => ("M", 1.0),
});

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Quantity<U> {
    pub value: f64,
    pub unit: U,
}

/// Molar masses are supplied by the caller in g/mol, not estimated by GENtle.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum BenchCalculationRequest {
    MassToAmount {
        mass: Quantity<MassUnit>,
        molar_mass_g_per_mol: f64,
        output_unit: AmountUnit,
    },
    AmountToMass {
        amount: Quantity<AmountUnit>,
        molar_mass_g_per_mol: f64,
        output_unit: MassUnit,
    },
    MassFromMolarity {
        molarity: Quantity<MolarityUnit>,
        final_volume: Quantity<VolumeUnit>,
        molar_mass_g_per_mol: f64,
        output_unit: MassUnit,
    },
    Dilution {
        stock: Quantity<MolarityUnit>,
        target: Quantity<MolarityUnit>,
        final_volume: Quantity<VolumeUnit>,
        output_unit: VolumeUnit,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum BenchCalculationValue {
    Amount {
        amount: Quantity<AmountUnit>,
    },
    Mass {
        mass: Quantity<MassUnit>,
    },
    Dilution {
        stock_volume: Quantity<VolumeUnit>,
        diluent_volume: Quantity<VolumeUnit>,
    },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BenchCalculationReport {
    pub schema: String,
    pub request: BenchCalculationRequest,
    pub result: BenchCalculationValue,
}
