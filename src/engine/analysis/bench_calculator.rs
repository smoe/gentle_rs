//! Pure bench arithmetic, independent of project state, files and network.

use super::{EngineError, GentleEngine};
#[cfg(any(feature = "desktop-gui", test))]
use gentle_protocol::bench_calculator::NucleicAcidBaseCounts;
use gentle_protocol::bench_calculator::{
    A260BulkMolecule, A260Model, A260OligoModelId, A260OligoPolymer, A260Reading, AmountUnit,
    BENCH_CALCULATION_SCHEMA, BenchCalculationReport, BenchCalculationRequest as Request,
    BenchCalculationValue as Value, MassUnit, MolarMassConversion, MolarityUnit, NucleicAcidEnds,
    NucleicAcidMassInput, NucleicAcidMolarMass, NucleicAcidMolecule, ProteinMolarMass, Quantity,
    VolumeUnit,
};

fn input(value: f64, label: &str, positive: bool) -> Result<f64, EngineError> {
    if !value.is_finite() || value < 0.0 || (positive && value == 0.0) {
        let bound = if positive { "positive" } else { "nonnegative" };
        return Err(EngineError::invalid_input(format!(
            "{label} must be finite and {bound}"
        )));
    }
    Ok(value)
}

fn representable(value: f64, nonzero: bool) -> Result<f64, EngineError> {
    if !value.is_finite() || (value == 0.0 && nonzero) {
        return Err(EngineError::invalid_input(
            "Calculation is outside the representable range; check input values and units",
        ));
    }
    Ok(if value == 0.0 { 0.0 } else { value })
}

fn base(value: f64, factor: f64, label: &str, positive: bool) -> Result<f64, EngineError> {
    let value = input(value, label, positive)?;
    representable(value * factor, value > 0.0)
}

fn mass_from_amount(moles: f64, mw: f64, unit: MassUnit) -> Result<Value, EngineError> {
    let mw = input(mw, "Molar mass (g/mol)", true)?;
    let grams = representable(moles * mw, moles > 0.0)?;
    Ok(Value::Mass {
        mass: Quantity {
            value: representable(grams / unit.factor(), grams > 0.0)?,
            unit,
        },
    })
}

fn amount_from_mass(
    mass: Quantity<MassUnit>,
    mw: f64,
    unit: AmountUnit,
) -> Result<Value, EngineError> {
    let grams = base(mass.value, mass.unit.factor(), "Mass", false)?;
    let mw = input(mw, "Molar mass (g/mol)", true)?;
    let moles = representable(grams / mw, grams > 0.0)?;
    Ok(Value::Amount {
        amount: Quantity {
            value: representable(moles / unit.factor(), moles > 0.0)?,
            unit,
        },
    })
}

fn mass_from_molarity(
    molarity: Quantity<MolarityUnit>,
    volume: Quantity<VolumeUnit>,
    mw: f64,
    unit: MassUnit,
) -> Result<Value, EngineError> {
    let molar = base(molarity.value, molarity.unit.factor(), "Molarity", false)?;
    let litres = base(volume.value, volume.unit.factor(), "Final volume", true)?;
    let moles = representable(molar * litres, molar > 0.0)?;
    mass_from_amount(moles, mw, unit)
}

fn convert_with_molar_mass(conversion: MolarMassConversion, mw: f64) -> Result<Value, EngineError> {
    match conversion {
        MolarMassConversion::MassToAmount { mass, output_unit } => {
            amount_from_mass(mass, mw, output_unit)
        }
        MolarMassConversion::AmountToMass {
            amount,
            output_unit,
        } => {
            let moles = base(amount.value, amount.unit.factor(), "Amount", false)?;
            mass_from_amount(moles, mw, output_unit)
        }
        MolarMassConversion::MassFromMolarity {
            molarity,
            final_volume,
            output_unit,
        } => mass_from_molarity(molarity, final_volume, mw, output_unit),
    }
}

fn estimate_protein_molar_mass(sequence: &str) -> Result<ProteinMolarMass, EngineError> {
    const CANONICAL_RESIDUES: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut residue_count = 0;
    for residue in sequence.bytes().filter(|byte| !byte.is_ascii_whitespace()) {
        if !CANONICAL_RESIDUES.contains(&residue.to_ascii_uppercase()) {
            return Err(EngineError::invalid_input(
                "Enter one plain protein sequence with canonical amino acids only (no FASTA header, ambiguity, gaps or stops)",
            ));
        }
        residue_count += 1;
        if residue_count > 100_000 {
            return Err(EngineError::invalid_input(
                "Protein mass estimation accepts at most 100000 residues",
            ));
        }
    }
    let estimate = crate::AMINO_ACIDS.protein_molecular_weight_kda(sequence);
    let mass_kda = estimate
        .molecular_weight_kda
        .ok_or_else(|| EngineError::invalid_input("Enter a nonempty protein sequence"))?;
    Ok(ProteinMolarMass {
        model: "gentle_unmodified_polypeptide_v1".into(),
        residue_count: estimate.residue_count,
        g_per_mol: mass_kda * 1_000.0,
    })
}

fn dilution_from_volumes(
    stock: Quantity<MolarityUnit>,
    stock_volume: Quantity<VolumeUnit>,
    diluent_volume: Quantity<VolumeUnit>,
    output_unit: VolumeUnit,
) -> Result<Value, EngineError> {
    let stock_molar = base(stock.value, stock.unit.factor(), "Stock molarity", true)?;
    let stock_litres = base(
        stock_volume.value,
        stock_volume.unit.factor(),
        "Stock volume",
        false,
    )?;
    let diluent_litres = base(
        diluent_volume.value,
        diluent_volume.unit.factor(),
        "Diluent volume",
        false,
    )?;
    if stock_litres == 0.0 && diluent_litres == 0.0 {
        return Err(EngineError::invalid_input(
            "At least one of the stock and diluent volumes must be positive",
        ));
    }
    let final_litres = representable(stock_litres + diluent_litres, true)?;
    let concentration = if diluent_litres == 0.0 {
        stock.value
    } else {
        let fraction = representable(stock_litres / final_litres, stock_litres > 0.0)?;
        let molar = representable(stock_molar * fraction, stock_litres > 0.0)?;
        representable(molar / stock.unit.factor(), stock_litres > 0.0)?
    };
    Ok(Value::DilutionFromVolumes {
        final_volume: Quantity {
            value: representable(final_litres / output_unit.factor(), true)?,
            unit: output_unit,
        },
        concentration: Quantity {
            value: concentration,
            unit: stock.unit,
        },
    })
}

fn estimate_molar_mass(spec: NucleicAcidMassInput) -> Result<NucleicAcidMolarMass, EngineError> {
    let counts = spec.counts;
    let input_strand_bases = [counts.a, counts.c, counts.g, counts.t, counts.u]
        .into_iter()
        .try_fold(0_u64, u64::checked_add)
        .filter(|&n| (1..=1_000_000_000).contains(&n))
        .ok_or_else(|| {
            EngineError::invalid_input("Use 1 to 1000000000 bases on the input strand")
        })?;
    let rna = spec.molecule == NucleicAcidMolecule::SingleStrandedRna;
    if (rna && counts.t != 0) || (!rna && counts.u != 0) {
        return Err(EngineError::invalid_input(
            "Supply T only for DNA and U only for RNA",
        ));
    }

    // Applied Biosystems Expedite 8900 guide, Table 6-3: residue masses in g/mol.
    const DNA: [f64; 4] = [313.2114, 289.1863, 329.2108, 304.1981];
    const RNA: [f64; 4] = [329.2108, 305.1857, 345.2102, 306.1704];
    let correction_per_strand = match spec.ends {
        NucleicAcidEnds::Hydroxyl => -61.9646,
        NucleicAcidEnds::FivePrimeMonophosphate => 18.0153, // Add water to open the backbone.
        NucleicAcidEnds::CovalentlyClosed => 0.0,
    };
    let (a, c, g, pyrimidine) = (counts.a, counts.c, counts.g, counts.t + counts.u);
    let (counts, strand_count) = if spec.molecule == NucleicAcidMolecule::DoubleStrandedDna {
        ([a + pyrimidine, c + g, c + g, a + pyrimidine], 2)
    } else {
        ([a, c, g, pyrimidine], 1)
    };
    let residue_sum: f64 = counts
        .into_iter()
        .zip(if rna { RNA } else { DNA })
        .map(|(count, mass)| count as f64 * mass)
        .sum();
    Ok(NucleicAcidMolarMass {
        model: "unmodified_nucleic_acid_residue_sum_v1".into(),
        input_strand_bases,
        strand_count,
        g_per_mol: residue_sum + f64::from(strand_count) * correction_per_strand,
    })
}

fn base_index(byte: u8, rna: bool) -> Result<usize, EngineError> {
    match byte.to_ascii_uppercase() {
        b'A' => Ok(0),
        b'C' => Ok(1),
        b'G' => Ok(2),
        b'T' if !rna => Ok(3),
        b'U' if rna => Ok(3),
        _ => {
            let alphabet = if rna {
                "A, C, G and U"
            } else {
                "A, C, G and T"
            };
            Err(EngineError::invalid_input(format!(
                "Use plain sequence containing only {alphabet} (no FASTA header or ambiguous bases)"
            )))
        }
    }
}

fn oligo_extinction_260(polymer: A260OligoPolymer, sequence: &str) -> Result<u32, EngineError> {
    // Eurofins Genomics at 260 nm, using only the two homogeneous-polymer blocks.
    // Pair rows index the first base and columns the next, in A, C, G, T/U order.
    const DNA_PAIRS: [[u32; 4]; 4] = [
        [27400, 21100, 25200, 23400],
        [21200, 14600, 17600, 16200],
        [25000, 18000, 21600, 19000],
        [22800, 15200, 20000, 16800],
    ];
    const RNA_PAIRS: [[u32; 4]; 4] = [
        [27400, 21000, 25200, 24600],
        [21000, 14200, 17400, 17200],
        [25000, 17800, 21600, 20000],
        [24000, 16200, 21200, 19600],
    ];
    let (pairs, singles) = match polymer {
        A260OligoPolymer::Dna => (&DNA_PAIRS, [15400, 7400, 11500, 8700]),
        A260OligoPolymer::Rna => (&RNA_PAIRS, [15400, 7200, 11500, 9900]),
    };
    let rna = polymer == A260OligoPolymer::Rna;
    let mut bases = sequence
        .bytes()
        .filter(|b| !b.is_ascii_whitespace())
        .map(|b| base_index(b, rna));
    let mut previous = bases.next().ok_or_else(|| {
        EngineError::invalid_input("Enter an oligo of 1 to 100 unmodified bases")
    })??;
    let mut coefficient = singles[previous];
    for (i, base) in bases.enumerate() {
        if i >= 99 {
            return Err(EngineError::invalid_input(
                "Enter an oligo of 1 to 100 unmodified bases",
            ));
        }
        let current = base?;
        // The first update replaces the leading monomer with a pair. Each
        // subsequent update subtracts the double-counted internal base.
        coefficient += pairs[previous][current] - singles[previous];
        previous = current;
    }
    Ok(coefficient)
}

fn a260_molar_concentration(
    original: f64,
    coefficient: f64,
) -> Result<Quantity<MolarityUnit>, EngineError> {
    let molar = representable(original / coefficient, original > 0.0)?;
    let unit = MolarityUnit::Um;
    Ok(Quantity {
        value: representable(molar / unit.factor(), molar > 0.0)?,
        unit,
    })
}

fn a260_concentration(
    reading: A260Reading,
    dilution_fold: f64,
    model: &A260Model,
) -> Result<Value, EngineError> {
    let (absorbance, path_length_cm) = match reading {
        A260Reading::Raw {
            absorbance,
            path_length_cm,
        } => (
            absorbance,
            input(path_length_cm, "Optical path length (cm)", true)?,
        ),
        A260Reading::NormalizedToOneCm { absorbance } => (absorbance, 1.0),
    };
    let absorbance = input(absorbance, "Blank-corrected A260", false)?;
    let dilution_fold = input(dilution_fold, "Dilution fold", true)?;
    if dilution_fold < 1.0 {
        return Err(EngineError::invalid_input(
            "Dilution fold must be at least one (use one if undiluted)",
        ));
    }
    let normalized = representable(absorbance / path_length_cm, absorbance > 0.0)?;
    let original = representable(normalized * dilution_fold, absorbance > 0.0)?;
    match model {
        A260Model::Bulk { molecule } => {
            // Bulk conversion factors documented in the NanoDrop Lite user guide.
            let factor = match molecule {
                A260BulkMolecule::DoubleStrandedDna => 50.0,
                A260BulkMolecule::SingleStrandedDna => 33.0,
                A260BulkMolecule::Rna => 40.0,
            };
            Ok(Value::A260BulkMassConcentration {
                concentration_ng_per_ul: representable(original * factor, absorbance > 0.0)?,
                factor_ng_cm_per_ul: factor,
            })
        }
        A260Model::SuppliedMolarExtinction {
            coefficient_l_per_mol_cm,
        } => {
            let coefficient = input(
                *coefficient_l_per_mol_cm,
                "Molar extinction coefficient at 260 nm",
                true,
            )?;
            Ok(Value::A260MolarConcentration {
                concentration: a260_molar_concentration(original, coefficient)?,
            })
        }
        A260Model::OligoNearestNeighbor { polymer, sequence } => {
            let coefficient = oligo_extinction_260(*polymer, sequence)?;
            Ok(Value::A260OligoConcentration {
                concentration: a260_molar_concentration(original, f64::from(coefficient))?,
                coefficient_l_per_mol_cm: coefficient,
                model_id: A260OligoModelId::EurofinsNearestNeighborV1,
            })
        }
    }
}

impl GentleEngine {
    /// Count canonical bases in plain pasted text; whitespace and case are ignored.
    #[cfg(any(feature = "desktop-gui", test))]
    pub(crate) fn count_bench_nucleic_acid_bases(
        sequence: &str,
        molecule: NucleicAcidMolecule,
    ) -> Result<NucleicAcidBaseCounts, EngineError> {
        let rna = molecule == NucleicAcidMolecule::SingleStrandedRna;
        let mut counts = NucleicAcidBaseCounts::default();
        for byte in sequence.bytes().filter(|b| !b.is_ascii_whitespace()) {
            let count = match base_index(byte, rna)? {
                0 => &mut counts.a,
                1 => &mut counts.c,
                2 => &mut counts.g,
                _ if rna => &mut counts.u,
                _ => &mut counts.t,
            };
            *count += 1;
        }
        Ok(counts)
    }

    /// Evaluate one request without consulting or modifying the running project.
    pub fn compute_bench_calculation(
        request: Request,
    ) -> Result<BenchCalculationReport, EngineError> {
        let mut nucleic_acid_molar_mass = None;
        let mut protein_molar_mass = None;
        let result = match request {
            Request::MassToAmount {
                mass,
                molar_mass_g_per_mol,
                output_unit,
            } => amount_from_mass(mass, molar_mass_g_per_mol, output_unit)?,
            Request::AmountToMass {
                amount,
                molar_mass_g_per_mol,
                output_unit,
            } => {
                let moles = base(amount.value, amount.unit.factor(), "Amount", false)?;
                mass_from_amount(moles, molar_mass_g_per_mol, output_unit)?
            }
            Request::MassFromMolarity {
                molarity,
                final_volume,
                molar_mass_g_per_mol,
                output_unit,
            } => mass_from_molarity(molarity, final_volume, molar_mass_g_per_mol, output_unit)?,
            Request::NucleicAcidConversion {
                nucleic_acid,
                conversion,
            } => {
                let estimate = estimate_molar_mass(nucleic_acid)?;
                let mw = estimate.g_per_mol;
                nucleic_acid_molar_mass = Some(estimate);
                convert_with_molar_mass(conversion, mw)?
            }
            Request::ProteinConversion {
                ref sequence,
                conversion,
            } => {
                let estimate = estimate_protein_molar_mass(sequence)?;
                let mw = estimate.g_per_mol;
                protein_molar_mass = Some(estimate);
                convert_with_molar_mass(conversion, mw)?
            }
            Request::Dilution {
                stock,
                target,
                final_volume,
                output_unit,
            } => {
                let stock = base(stock.value, stock.unit.factor(), "Stock molarity", true)?;
                let mut target =
                    base(target.value, target.unit.factor(), "Target molarity", false)?;
                let litres = base(
                    final_volume.value,
                    final_volume.unit.factor(),
                    "Final volume",
                    true,
                )?;
                // Equivalent values in different units can round to adjacent floats.
                if (target - stock).abs() <= 4.0 * f64::EPSILON * stock {
                    target = stock;
                }
                if target > stock {
                    return Err(EngineError::invalid_input(
                        "Target molarity exceeds the stock; a dilution cannot raise concentration",
                    ));
                }
                let volume = representable(litres / output_unit.factor(), true)?;
                let fraction = representable(target / stock, target > 0.0)?;
                let stock_vol = representable(fraction * volume, target > 0.0)?;
                Value::Dilution {
                    stock_volume: Quantity {
                        value: stock_vol,
                        unit: output_unit,
                    },
                    diluent_volume: Quantity {
                        value: representable(((stock - target) / stock) * volume, target < stock)?,
                        unit: output_unit,
                    },
                }
            }
            Request::DilutionFromVolumes {
                stock,
                stock_volume,
                diluent_volume,
                output_unit,
            } => dilution_from_volumes(stock, stock_volume, diluent_volume, output_unit)?,
            Request::A260Concentration {
                reading,
                dilution_fold,
                ref model,
            } => a260_concentration(reading, dilution_fold, model)?,
        };
        Ok(BenchCalculationReport {
            schema: BENCH_CALCULATION_SCHEMA.into(),
            request,
            result,
            nucleic_acid_molar_mass,
            protein_molar_mass,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gentle_protocol::bench_calculator::NucleicAcidConversion;

    fn quantity<U>(value: f64, unit: U) -> Quantity<U> {
        Quantity { value, unit }
    }

    fn close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() <= 1e-10 * expected.abs().max(1.0),
            "{actual} != {expected}"
        );
    }

    #[test]
    fn bench_calculation_mass_amount_round_trip_with_different_units() {
        let report = GentleEngine::compute_bench_calculation(Request::MassToAmount {
            mass: quantity(100.0, MassUnit::Ng),
            molar_mass_g_per_mol: 50_000.0,
            output_unit: AmountUnit::Pmol,
        })
        .unwrap();
        let Value::Amount { amount } = report.result else {
            panic!("expected amount")
        };
        assert_eq!(amount.unit, AmountUnit::Pmol);
        close(amount.value, 2.0);
        let back = GentleEngine::compute_bench_calculation(Request::AmountToMass {
            amount,
            molar_mass_g_per_mol: 50_000.0,
            output_unit: MassUnit::Ug,
        })
        .unwrap();
        assert!(
            serde_json::to_value(&back)
                .unwrap()
                .get("nucleic_acid_molar_mass")
                .is_none()
        );
        let Value::Mass { mass } = back.result else {
            panic!("expected mass")
        };
        assert_eq!(mass.unit, MassUnit::Ug);
        close(mass.value, 0.1);
    }

    #[test]
    fn bench_protein_conversion_uses_shared_residue_masses_and_round_trips() {
        let request: Request = serde_json::from_value(serde_json::json!({
            "kind": "protein_conversion",
            "sequence": "a\nG",
            "conversion": {
                "kind": "amount_to_mass",
                "amount": {"value": 1.0, "unit": "pmol"},
                "output_unit": "ng"
            }
        }))
        .unwrap();
        let report = GentleEngine::compute_bench_calculation(request.clone()).unwrap();
        let estimate = report.protein_molar_mass.as_ref().unwrap();
        assert_eq!(estimate.model, "gentle_unmodified_polypeptide_v1");
        assert_eq!(estimate.residue_count, 2);
        assert!(report.nucleic_acid_molar_mass.is_none());
        let expected = 18.015_28 + f64::from(71.0788_f32) + f64::from(57.0519_f32);
        close(estimate.g_per_mol, expected);
        let Value::Mass { mass } = report.result else {
            panic!("expected mass")
        };
        close(mass.value, expected / 1_000.0);
        let json = serde_json::to_value(&report).unwrap();
        assert_eq!(
            serde_json::from_value::<BenchCalculationReport>(json).unwrap(),
            report
        );

        let back = GentleEngine::compute_bench_calculation(Request::ProteinConversion {
            sequence: "AG".into(),
            conversion: MolarMassConversion::MassToAmount {
                mass,
                output_unit: AmountUnit::Pmol,
            },
        })
        .unwrap();
        let Value::Amount { amount } = back.result else {
            panic!("expected amount")
        };
        close(amount.value, 1.0);
    }

    #[test]
    fn bench_protein_conversion_rejects_stops_ambiguity_and_unbounded_input() {
        for sequence in ["", "  ", "AX", "A|G", "A*G", "A-G", ">chain\nAG"] {
            assert!(
                estimate_protein_molar_mass(sequence).is_err(),
                "{sequence:?}"
            );
        }
        assert!(estimate_protein_molar_mass(&"A".repeat(100_001)).is_err());
    }

    #[test]
    fn bench_calculation_molar_mass_models_composition_strands_and_ends() {
        for (molecule, ends, text, expected, strands) in [
            (
                NucleicAcidMolecule::SingleStrandedDna,
                NucleicAcidEnds::Hydroxyl,
                "a\nC",
                540.4331,
                1,
            ),
            (
                NucleicAcidMolecule::DoubleStrandedDna,
                NucleicAcidEnds::Hydroxyl,
                "AC",
                1111.8774,
                2,
            ),
            (
                NucleicAcidMolecule::DoubleStrandedDna,
                NucleicAcidEnds::Hydroxyl,
                "GT",
                1111.8774,
                2,
            ),
            (
                NucleicAcidMolecule::SingleStrandedRna,
                NucleicAcidEnds::FivePrimeMonophosphate,
                "AU",
                653.3965,
                1,
            ),
            (
                NucleicAcidMolecule::SingleStrandedDna,
                NucleicAcidEnds::CovalentlyClosed,
                "AC",
                602.3977,
                1,
            ),
        ] {
            let counts = GentleEngine::count_bench_nucleic_acid_bases(text, molecule).unwrap();
            let report = estimate_molar_mass(NucleicAcidMassInput {
                molecule,
                ends,
                counts,
            })
            .unwrap();
            close(report.g_per_mol, expected);
            assert_eq!(report.input_strand_bases, 2);
            assert_eq!(report.strand_count, strands);
        }
    }

    #[test]
    fn bench_calculation_sequence_mass_works_for_all_three_conversions_and_round_trips() {
        let request: Request = serde_json::from_value(serde_json::json!({
            "kind": "nucleic_acid_conversion",
            "nucleic_acid": {
                "molecule": "double_stranded_dna",
                "ends": "hydroxyl",
                "counts": {"a": 1, "c": 1}
            },
            "conversion": {
                "kind": "mass_from_molarity",
                "molarity": {"value": 20, "unit": "nM"},
                "final_volume": {"value": 50, "unit": "uL"},
                "output_unit": "ng"
            }
        }))
        .unwrap();
        let report = GentleEngine::compute_bench_calculation(request.clone()).unwrap();
        let Value::Mass { mass } = report.result else {
            panic!("expected mass");
        };
        assert_eq!(mass.unit, MassUnit::Ng);
        close(mass.value, 1.1118774);
        let json = serde_json::to_value(&report).unwrap();
        assert_eq!(
            json["nucleic_acid_molar_mass"]["model"],
            "unmodified_nucleic_acid_residue_sum_v1"
        );
        assert_eq!(
            serde_json::from_value::<BenchCalculationReport>(json).unwrap(),
            report
        );
        let Request::NucleicAcidConversion { nucleic_acid, .. } = request else {
            panic!("expected a composition-based request");
        };
        let compute = |conversion| {
            GentleEngine::compute_bench_calculation(Request::NucleicAcidConversion {
                nucleic_acid,
                conversion,
            })
            .unwrap()
            .result
        };
        let Value::Amount { amount } = compute(NucleicAcidConversion::MassToAmount {
            mass,
            output_unit: AmountUnit::Pmol,
        }) else {
            panic!("expected amount");
        };
        close(amount.value, 1.0);
        let Value::Mass { mass: recovered } = compute(NucleicAcidConversion::AmountToMass {
            amount,
            output_unit: MassUnit::Ng,
        }) else {
            panic!("expected mass");
        };
        close(recovered.value, mass.value);
    }

    #[test]
    fn bench_calculation_rejects_noncanonical_bases_and_invalid_counts() {
        use NucleicAcidMolecule::{SingleStrandedDna, SingleStrandedRna};
        for (molecule, text) in [
            (SingleStrandedDna, ">header\nACGT"),
            (SingleStrandedDna, "ACNT"),
            (SingleStrandedDna, "ACU"),
            (SingleStrandedRna, "ACT"),
        ] {
            assert!(GentleEngine::count_bench_nucleic_acid_bases(text, molecule).is_err());
        }
        for (molecule, counts) in [
            (SingleStrandedDna, NucleicAcidBaseCounts::default()),
            (
                SingleStrandedDna,
                NucleicAcidBaseCounts {
                    u: 1,
                    ..Default::default()
                },
            ),
            (
                SingleStrandedRna,
                NucleicAcidBaseCounts {
                    t: 1,
                    ..Default::default()
                },
            ),
            (
                SingleStrandedDna,
                NucleicAcidBaseCounts {
                    a: 1_000_000_001,
                    ..Default::default()
                },
            ),
            (
                SingleStrandedDna,
                NucleicAcidBaseCounts {
                    a: u64::MAX,
                    c: 1,
                    ..Default::default()
                },
            ),
        ] {
            assert!(
                estimate_molar_mass(NucleicAcidMassInput {
                    molecule,
                    ends: NucleicAcidEnds::Hydroxyl,
                    counts,
                })
                .is_err()
            );
        }
    }

    #[test]
    fn bench_calculation_a260_uses_the_declared_path_basis_and_bulk_factor() {
        let readings = [
            A260Reading::Raw {
                absorbance: 0.02,
                path_length_cm: 0.1,
            },
            A260Reading::NormalizedToOneCm { absorbance: 0.2 },
        ];
        for reading in readings {
            for (molecule, factor) in [
                (A260BulkMolecule::DoubleStrandedDna, 50.0),
                (A260BulkMolecule::SingleStrandedDna, 33.0),
                (A260BulkMolecule::Rna, 40.0),
            ] {
                let request = Request::A260Concentration {
                    reading,
                    dilution_fold: 5.0,
                    model: A260Model::Bulk { molecule },
                };
                let report = GentleEngine::compute_bench_calculation(request.clone()).unwrap();
                assert_eq!(report.request, request);
                let Value::A260BulkMassConcentration {
                    concentration_ng_per_ul,
                    factor_ng_cm_per_ul,
                } = report.result
                else {
                    panic!("expected bulk mass concentration");
                };
                close(concentration_ng_per_ul, factor);
                assert_eq!(factor_ng_cm_per_ul, factor);
            }
        }
    }

    #[test]
    fn bench_calculation_a260_molar_coefficient_round_trips_through_the_wire() {
        let request: Request = serde_json::from_value(serde_json::json!({
            "kind": "a260_concentration",
            "reading": {"kind": "normalized_to_one_cm", "absorbance": 0.2},
            "dilution_fold": 5,
            "model": {"kind": "supplied_molar_extinction", "coefficient_l_per_mol_cm": 100000}
        }))
        .unwrap();
        let report = GentleEngine::compute_bench_calculation(request).unwrap();
        let Value::A260MolarConcentration { concentration } = report.result else {
            panic!("expected molar concentration");
        };
        assert_eq!(concentration.unit, MolarityUnit::Um);
        close(concentration.value, 10.0);
        let encoded = serde_json::to_value(&report).unwrap();
        assert_eq!(encoded["result"]["kind"], "a260_molar_concentration");
        assert_eq!(encoded["result"]["concentration"]["unit"], "uM");
        assert_eq!(
            serde_json::from_value::<BenchCalculationReport>(encoded).unwrap(),
            report,
        );
    }

    #[test]
    fn bench_calculation_a260_oligo_coefficients_use_ordered_neighbors_and_internal_bases() {
        use A260OligoPolymer::{Dna, Rna};
        for (polymer, sequence, expected) in [
            (Dna, "A", 15400),
            (Rna, "u", 9900),
            (Dna, "AC", 21100),
            (Dna, "CA", 21200),
            (Dna, "ACA", 34900),
            (Dna, "AAC", 33100),
            (Dna, "ATC", 29900),
            (Rna, "aU\nc", 30900),
        ] {
            assert_eq!(oligo_extinction_260(polymer, sequence).unwrap(), expected);
        }
        assert_eq!(
            oligo_extinction_260(Dna, &"A".repeat(100)).unwrap(),
            1_203_400
        );
        assert!(oligo_extinction_260(Dna, &"A".repeat(101)).is_err());
        for (polymer, sequence) in [
            (Dna, ""),
            (Dna, "AU"),
            (Rna, "AT"),
            (Rna, "ANC"),
            (Dna, ">x\nA"),
        ] {
            assert!(oligo_extinction_260(polymer, sequence).is_err());
        }
    }

    #[test]
    fn bench_calculation_a260_oligo_reports_assumptions_and_corrects_dilution_and_path() {
        let request: Request = serde_json::from_value(serde_json::json!({
            "kind": "a260_concentration",
            "reading": {"kind":"raw", "absorbance":0.00309, "path_length_cm":0.1},
            "dilution_fold": 10,
            "model": {"kind":"oligo_nearest_neighbor", "polymer":"rna", "sequence":"AUC"}
        }))
        .unwrap();
        let report = GentleEngine::compute_bench_calculation(request.clone()).unwrap();
        assert_eq!(report.request, request);
        let Value::A260OligoConcentration {
            concentration,
            coefficient_l_per_mol_cm,
            model_id,
        } = report.result
        else {
            panic!("expected estimated oligo concentration");
        };
        assert_eq!(coefficient_l_per_mol_cm, 30900);
        assert_eq!(model_id, A260OligoModelId::EurofinsNearestNeighborV1);
        assert_eq!(concentration.unit, MolarityUnit::Um);
        close(concentration.value, 10.0);
        let json = serde_json::to_value(&report).unwrap();
        assert_eq!(json["result"]["model_id"], "eurofins_nearest_neighbor_v1");
        assert_eq!(
            serde_json::from_value::<BenchCalculationReport>(json).unwrap(),
            report
        );
    }

    #[test]
    fn bench_calculation_a260_refuses_invalid_or_contradictory_inputs() {
        for (absorbance, path_length_cm, dilution_fold, coefficient) in [
            (-0.1, 1.0, 1.0, 100000.0),
            (0.1, 0.0, 1.0, 100000.0),
            (0.1, 1.0, 0.5, 100000.0),
            (0.1, 1.0, 1.0, 0.0),
            (0.1, 1.0, 1.0, f64::INFINITY),
            (f64::NAN, 1.0, 1.0, 100000.0),
        ] {
            assert!(
                GentleEngine::compute_bench_calculation(Request::A260Concentration {
                    reading: A260Reading::Raw {
                        absorbance,
                        path_length_cm
                    },
                    dilution_fold,
                    model: A260Model::SuppliedMolarExtinction {
                        coefficient_l_per_mol_cm: coefficient,
                    },
                })
                .is_err()
            );
        }
        assert!(
            serde_json::from_value::<A260Reading>(serde_json::json!({
                "kind": "normalized_to_one_cm", "absorbance": 0.2, "path_length_cm": 0.1
            }))
            .is_err()
        );
    }

    #[test]
    fn bench_calculation_mass_from_molarity_accounts_for_mixed_units() {
        let request = Request::MassFromMolarity {
            molarity: quantity(100.0, MolarityUnit::Nm),
            final_volume: quantity(100.0, VolumeUnit::Ul),
            molar_mass_g_per_mol: 50_000.0,
            output_unit: MassUnit::Ng,
        };
        let report = GentleEngine::compute_bench_calculation(request.clone()).unwrap();
        assert_eq!(report.request, request);
        let Value::Mass { mass } = report.result else {
            panic!("expected mass")
        };
        close(mass.value, 500.0);
    }

    #[test]
    fn bench_calculation_dilution_checks_mixed_units_and_limiting_cases() {
        for (target_molarity, expected_stock, expected_diluent) in [
            (250.0, 5.0, 1995.0),
            (0.0, 0.0, 2000.0),
            (100_000.0, 2000.0, 0.0),
        ] {
            let report = GentleEngine::compute_bench_calculation(Request::Dilution {
                stock: quantity(100.0, MolarityUnit::Um),
                target: quantity(target_molarity, MolarityUnit::Nm),
                final_volume: quantity(2.0, VolumeUnit::Ml),
                output_unit: VolumeUnit::Ul,
            })
            .unwrap();
            let Value::Dilution {
                stock_volume,
                diluent_volume,
            } = report.result
            else {
                panic!("expected dilution")
            };
            assert_eq!(stock_volume.unit, VolumeUnit::Ul);
            close(stock_volume.value, expected_stock);
            close(diluent_volume.value, expected_diluent);
            let replay = GentleEngine::compute_bench_calculation(Request::DilutionFromVolumes {
                stock: quantity(100.0, MolarityUnit::Um),
                stock_volume,
                diluent_volume: quantity(diluent_volume.value / 1000.0, VolumeUnit::Ml),
                output_unit: VolumeUnit::Ml,
            })
            .unwrap();
            let Value::DilutionFromVolumes {
                final_volume,
                concentration,
            } = replay.result
            else {
                panic!("expected dilution from known volumes");
            };
            assert_eq!(final_volume.unit, VolumeUnit::Ml);
            close(final_volume.value, 2.0);
            assert_eq!(concentration.unit, MolarityUnit::Um);
            close(concentration.value, target_molarity / 1000.0);
        }
    }

    #[test]
    fn bench_calculation_dilution_from_volumes_rejects_empty_or_invalid_mixes() {
        for (stock_volume, diluent_volume) in [
            (0.0, 0.0),
            (-1.0, 10.0),
            (10.0, -1.0),
            (f64::INFINITY, 0.0),
            (0.0, f64::NAN),
            (f64::MAX, f64::MAX),
        ] {
            assert!(
                GentleEngine::compute_bench_calculation(Request::DilutionFromVolumes {
                    stock: quantity(1.0, MolarityUnit::M),
                    stock_volume: quantity(stock_volume, VolumeUnit::L),
                    diluent_volume: quantity(diluent_volume, VolumeUnit::L),
                    output_unit: VolumeUnit::L,
                })
                .is_err()
            );
        }
    }

    #[test]
    fn bench_calculation_rejects_bad_inputs_and_unrepresentable_extremes() {
        let compute = GentleEngine::compute_bench_calculation;
        for value in [-1.0, f64::NAN, f64::INFINITY] {
            assert!(
                compute(Request::MassToAmount {
                    mass: quantity(value, MassUnit::Ng),
                    molar_mass_g_per_mol: 1.0,
                    output_unit: AmountUnit::Pmol,
                })
                .is_err()
            );
        }
        for mw in [0.0, -1.0, f64::MAX] {
            assert!(
                compute(Request::AmountToMass {
                    amount: quantity(2.0, AmountUnit::Mol),
                    molar_mass_g_per_mol: mw,
                    output_unit: MassUnit::G,
                })
                .is_err()
            );
        }
        for (stock, target, vol) in [
            (0.0, 0.0, 20.0),
            (1.0, 2.0, 20.0),
            (1.0, 1.0, 0.0),
            (1.0, 1.0, -20.0),
        ] {
            assert!(
                compute(Request::Dilution {
                    stock: quantity(stock, MolarityUnit::Um),
                    target: quantity(target, MolarityUnit::Um),
                    final_volume: quantity(vol, VolumeUnit::Ul),
                    output_unit: VolumeUnit::Ul,
                })
                .is_err()
            );
        }
        assert!(
            compute(Request::MassToAmount {
                mass: quantity(f64::from_bits(1), MassUnit::Pg),
                molar_mass_g_per_mol: 1.0,
                output_unit: AmountUnit::Mol,
            })
            .is_err()
        );
        assert!(
            serde_json::from_value::<Request>(serde_json::json!({
                "kind":"mass_to_amount", "mass":{"value":5,"unit":"mL"},
                "molar_mass_g_per_mol":50000,"output_unit":"pmol"
            }))
            .is_err()
        );
    }
}
