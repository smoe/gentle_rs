//! Pure bench arithmetic. No project, molecular model, files or network are needed.

use super::{EngineError, GentleEngine};
use gentle_protocol::bench_calculator::{
    A260BulkMolecule, A260Model, A260Reading, BENCH_CALCULATION_SCHEMA, BenchCalculationReport,
    BenchCalculationRequest as Request, BenchCalculationValue as Value, MassUnit, MolarityUnit,
    Quantity,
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

fn a260_concentration(
    reading: A260Reading,
    dilution_fold: f64,
    model: A260Model,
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
                coefficient_l_per_mol_cm,
                "Molar extinction coefficient at 260 nm",
                true,
            )?;
            let molar = representable(original / coefficient, absorbance > 0.0)?;
            let unit = MolarityUnit::Um;
            Ok(Value::A260MolarConcentration {
                concentration: Quantity {
                    value: representable(molar / unit.factor(), absorbance > 0.0)?,
                    unit,
                },
            })
        }
    }
}

impl GentleEngine {
    /// Evaluate one request without consulting or modifying the running project.
    pub fn compute_bench_calculation(
        request: Request,
    ) -> Result<BenchCalculationReport, EngineError> {
        let result = match request {
            Request::MassToAmount {
                mass,
                molar_mass_g_per_mol,
                output_unit,
            } => {
                let grams = base(mass.value, mass.unit.factor(), "Mass", false)?;
                let mw = input(molar_mass_g_per_mol, "Molar mass (g/mol)", true)?;
                let moles = representable(grams / mw, grams > 0.0)?;
                Value::Amount {
                    amount: Quantity {
                        value: representable(moles / output_unit.factor(), moles > 0.0)?,
                        unit: output_unit,
                    },
                }
            }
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
            } => {
                let molar = base(molarity.value, molarity.unit.factor(), "Molarity", false)?;
                let litres = base(
                    final_volume.value,
                    final_volume.unit.factor(),
                    "Final volume",
                    true,
                )?;
                let moles = representable(molar * litres, molar > 0.0)?;
                mass_from_amount(moles, molar_mass_g_per_mol, output_unit)?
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
            Request::A260Concentration {
                reading,
                dilution_fold,
                model,
            } => a260_concentration(reading, dilution_fold, model)?,
        };
        Ok(BenchCalculationReport {
            schema: BENCH_CALCULATION_SCHEMA.into(),
            request,
            result,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gentle_protocol::bench_calculator::{AmountUnit, VolumeUnit};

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
        let Value::Mass { mass } = back.result else {
            panic!("expected mass")
        };
        assert_eq!(mass.unit, MassUnit::Ug);
        close(mass.value, 0.1);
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
                let report = GentleEngine::compute_bench_calculation(request).unwrap();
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
        let report = GentleEngine::compute_bench_calculation(request).unwrap();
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
            close(
                stock_volume.value * 100_000.0 / (stock_volume.value + diluent_volume.value),
                target_molarity,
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
