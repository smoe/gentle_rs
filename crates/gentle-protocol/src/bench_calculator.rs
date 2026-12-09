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

/// The absorbance must be blank-corrected and its path-length basis explicit.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum A260Reading {
    Raw {
        absorbance: f64,
        path_length_cm: f64,
    },
    NormalizedToOneCm {
        absorbance: f64,
    },
}

/// Bulk approximation categories, not sequence-specific extinction coefficients.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum A260BulkMolecule {
    DoubleStrandedDna,
    SingleStrandedDna,
    Rna,
}

/// Canonical single-stranded oligo chemistry; no hybrids or duplexes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum A260OligoPolymer {
    Dna,
    Rna,
}

/// Choose a bulk factor, a supplied coefficient, or a single-oligo estimate.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum A260Model {
    Bulk {
        molecule: A260BulkMolecule,
    },
    SuppliedMolarExtinction {
        coefficient_l_per_mol_cm: f64,
    },
    OligoNearestNeighbor {
        polymer: A260OligoPolymer,
        sequence: String,
    },
}

/// The molecule represented by the counts. Duplex counts describe one strand.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NucleicAcidMolecule {
    SingleStrandedDna,
    DoubleStrandedDna,
    SingleStrandedRna,
}

/// End chemistry per strand, or a covalently closed molecule with no ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NucleicAcidEnds {
    Hydroxyl,
    FivePrimeMonophosphate,
    CovalentlyClosed,
}

/// Counts of canonical bases on a single input strand.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct NucleicAcidBaseCounts {
    pub a: u64,
    pub c: u64,
    pub g: u64,
    pub t: u64,
    pub u: u64,
}

/// Inputs for estimating the covalent molar mass of an unmodified molecule.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NucleicAcidMassInput {
    pub molecule: NucleicAcidMolecule,
    pub ends: NucleicAcidEnds,
    pub counts: NucleicAcidBaseCounts,
}

/// Unit conversions that can use the estimated molar mass.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum MolarMassConversion {
    MassToAmount {
        mass: Quantity<MassUnit>,
        output_unit: AmountUnit,
    },
    AmountToMass {
        amount: Quantity<AmountUnit>,
        output_unit: MassUnit,
    },
    MassFromMolarity {
        molarity: Quantity<MolarityUnit>,
        final_volume: Quantity<VolumeUnit>,
        output_unit: MassUnit,
    },
}

/// Compatibility name for the existing nucleic-acid conversion input.
pub type NucleicAcidConversion = MolarMassConversion;

/// A versioned estimate, without counterion, hydration or modification masses.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NucleicAcidMolarMass {
    pub model: String,
    pub input_strand_bases: u64,
    pub strand_count: u8,
    pub g_per_mol: f64,
}

/// Estimated molar mass of one unmodified linear polypeptide chain.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProteinMolarMass {
    pub model: String,
    pub residue_count: usize,
    pub g_per_mol: f64,
}

/// Unit-bearing inputs for the shared read-only calculator.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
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
    NucleicAcidConversion {
        nucleic_acid: NucleicAcidMassInput,
        conversion: NucleicAcidConversion,
    },
    ProteinConversion {
        sequence: String,
        conversion: MolarMassConversion,
    },
    Dilution {
        stock: Quantity<MolarityUnit>,
        target: Quantity<MolarityUnit>,
        final_volume: Quantity<VolumeUnit>,
        output_unit: VolumeUnit,
    },
    DilutionFromVolumes {
        stock: Quantity<MolarityUnit>,
        stock_volume: Quantity<VolumeUnit>,
        diluent_volume: Quantity<VolumeUnit>,
        output_unit: VolumeUnit,
    },
    A260Concentration {
        reading: A260Reading,
        dilution_fold: f64,
        model: A260Model,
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
    DilutionFromVolumes {
        final_volume: Quantity<VolumeUnit>,
        concentration: Quantity<MolarityUnit>,
    },
    A260BulkMassConcentration {
        concentration_ng_per_ul: f64,
        factor_ng_cm_per_ul: f64,
    },
    A260MolarConcentration {
        concentration: Quantity<MolarityUnit>,
    },
    A260OligoConcentration {
        concentration: Quantity<MolarityUnit>,
        coefficient_l_per_mol_cm: u32,
        model_id: A260OligoModelId,
    },
}

/// Citation ID for the tabulated coefficients in a predicted oligo result.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum A260OligoModelId {
    EurofinsNearestNeighborV1,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BenchCalculationReport {
    pub schema: String,
    pub request: BenchCalculationRequest,
    pub result: BenchCalculationValue,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nucleic_acid_molar_mass: Option<NucleicAcidMolarMass>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub protein_molar_mass: Option<ProteinMolarMass>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn bench_protein_conversion_wire_model_is_additive() {
        let payload = json!({
            "kind": "protein_conversion",
            "sequence": "AG",
            "conversion": {
                "kind": "amount_to_mass",
                "amount": {"value": 1.0, "unit": "pmol"},
                "output_unit": "ng"
            }
        });
        let request: BenchCalculationRequest = serde_json::from_value(payload.clone()).unwrap();
        assert!(matches!(
            request,
            BenchCalculationRequest::ProteinConversion { .. }
        ));
        assert_eq!(serde_json::to_value(request).unwrap(), payload);

        let legacy = json!({
            "schema": BENCH_CALCULATION_SCHEMA,
            "request": {
                "kind": "amount_to_mass",
                "amount": {"value": 1.0, "unit": "pmol"},
                "molar_mass_g_per_mol": 1000.0,
                "output_unit": "ng"
            },
            "result": {"kind": "mass", "mass": {"value": 1.0, "unit": "ng"}}
        });
        let report: BenchCalculationReport = serde_json::from_value(legacy.clone()).unwrap();
        assert!(report.protein_molar_mass.is_none());
        assert_eq!(serde_json::to_value(report).unwrap(), legacy);
    }
}
