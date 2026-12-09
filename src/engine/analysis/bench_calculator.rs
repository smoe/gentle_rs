//! Pure bench arithmetic. No project, molecular model, files or network are needed.

use super::{EngineError, GentleEngine};
use gentle_protocol::bench_calculator::{
    BENCH_CALCULATION_SCHEMA, BenchCalculationReport, BenchCalculationRequest as Request,
    BenchCalculationValue as Value, MassUnit, Quantity,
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
    use gentle_protocol::bench_calculator::{AmountUnit, MolarityUnit, VolumeUnit};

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
