//! Input and result presentation for the shared bench calculator.

use crate::{
    egui_compat::{HostedWindowSpec, show_hosted_window},
    engine::GentleEngine,
};
use eframe::egui;
use gentle_protocol::bench_calculator::{
    A260BulkMolecule, A260Model, A260Reading, AmountUnit, BenchCalculationRequest as Request,
    BenchCalculationValue as Value, MassUnit, MolarityUnit, Quantity, VolumeUnit,
};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    MassToAmount,
    AmountToMass,
    MassFromMolarity,
    Dilution,
    A260,
}

impl Mode {
    const ALL: [Self; 5] = [
        Self::MassToAmount,
        Self::AmountToMass,
        Self::MassFromMolarity,
        Self::Dilution,
        Self::A260,
    ];

    fn label(self) -> &'static str {
        match self {
            Self::MassToAmount => "Mass to amount",
            Self::AmountToMass => "Amount to mass",
            Self::MassFromMolarity => "Mass from molarity",
            Self::Dilution => "Dilution",
            Self::A260 => "Concentration from A260",
        }
    }
}

struct Field<U> {
    text: String,
    unit: U,
}

impl<U: Copy> Field<U> {
    fn new(unit: U) -> Self {
        Self {
            text: String::new(),
            unit,
        }
    }

    fn parse(&self, label: &str) -> Result<Quantity<U>, String> {
        Ok(Quantity {
            value: parse_number(&self.text, label)?,
            unit: self.unit,
        })
    }
}

fn parse_number(text: &str, label: &str) -> Result<f64, String> {
    text.trim()
        .parse()
        .map_err(|_| format!("Enter a number for {label}. Use a decimal point."))
}

fn number_input(ui: &mut egui::Ui, label: &str, text: &mut String) -> bool {
    ui.horizontal_wrapped(|ui| {
        ui.label(label);
        ui.add(egui::TextEdit::singleline(text).desired_width(100.0))
            .changed()
    })
    .inner
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum A260Choice {
    Bulk(A260BulkMolecule),
    SuppliedCoefficient,
}

impl A260Choice {
    const ALL: [Self; 4] = [
        Self::Bulk(A260BulkMolecule::DoubleStrandedDna),
        Self::Bulk(A260BulkMolecule::SingleStrandedDna),
        Self::Bulk(A260BulkMolecule::Rna),
        Self::SuppliedCoefficient,
    ];

    fn label(self) -> &'static str {
        match self {
            Self::Bulk(A260BulkMolecule::DoubleStrandedDna) => {
                "Double-stranded DNA (bulk estimate)"
            }
            Self::Bulk(A260BulkMolecule::SingleStrandedDna) => {
                "Single-stranded DNA (bulk estimate)"
            }
            Self::Bulk(A260BulkMolecule::Rna) => "RNA (bulk estimate)",
            Self::SuppliedCoefficient => "Known molar extinction coefficient",
        }
    }
}

struct A260Inputs {
    absorbance: String,
    normalized_to_one_cm: bool,
    path_length_cm: String,
    dilution_fold: String,
    choice: A260Choice,
    coefficient: String,
}

impl Default for A260Inputs {
    fn default() -> Self {
        Self {
            absorbance: String::new(),
            normalized_to_one_cm: false,
            path_length_cm: String::new(),
            dilution_fold: "1".into(),
            choice: A260Choice::Bulk(A260BulkMolecule::DoubleStrandedDna),
            coefficient: String::new(),
        }
    }
}

impl A260Inputs {
    fn request(&self) -> Result<Request, String> {
        let absorbance = parse_number(&self.absorbance, "blank-corrected A260")?;
        let reading = if self.normalized_to_one_cm {
            A260Reading::NormalizedToOneCm { absorbance }
        } else {
            A260Reading::Raw {
                absorbance,
                path_length_cm: parse_number(&self.path_length_cm, "optical path length")?,
            }
        };
        let model = match self.choice {
            A260Choice::Bulk(molecule) => A260Model::Bulk { molecule },
            A260Choice::SuppliedCoefficient => A260Model::SuppliedMolarExtinction {
                coefficient_l_per_mol_cm: parse_number(
                    &self.coefficient,
                    "molar extinction coefficient",
                )?,
            },
        };
        Ok(Request::A260Concentration {
            reading,
            dilution_fold: parse_number(&self.dilution_fold, "dilution fold")?,
            model,
        })
    }

    fn render(&mut self, ui: &mut egui::Ui) -> bool {
        let before = self.choice;
        egui::ComboBox::from_id_salt("a260_model")
            .selected_text(self.choice.label())
            .show_ui(ui, |ui| {
                for choice in A260Choice::ALL {
                    ui.selectable_value(&mut self.choice, choice, choice.label());
                }
            });
        let mut changed = self.choice != before;
        changed |= number_input(ui, "Blank-corrected A260", &mut self.absorbance);
        changed |= ui
            .checkbox(&mut self.normalized_to_one_cm, "Reading already normalized to 1 cm")
            .on_hover_text("Check the instrument report. Do not divide a normalized reading by the physical path again.")
            .changed();
        if !self.normalized_to_one_cm {
            changed |= number_input(ui, "Optical path length (cm)", &mut self.path_length_cm);
        }
        changed |= number_input(
            ui,
            "Dilution fold (1 if undiluted)",
            &mut self.dilution_fold,
        );
        if self.choice == A260Choice::SuppliedCoefficient {
            changed |= number_input(
                ui,
                "Coefficient at 260 nm (L/mol/cm)",
                &mut self.coefficient,
            );
        }
        ui.small("A260 alone does not distinguish contaminants or verify sample purity.");
        changed
    }
}

fn unit_picker<U: Copy + PartialEq>(
    ui: &mut egui::Ui,
    label: &str,
    unit: &mut U,
    units: &[U],
    symbol: impl Fn(U) -> &'static str,
) -> bool {
    let before = *unit;
    egui::ComboBox::from_id_salt(label)
        .selected_text(symbol(*unit))
        .show_ui(ui, |ui| {
            for &choice in units {
                ui.selectable_value(unit, choice, symbol(choice));
            }
        });
    *unit != before
}

fn field<U: Copy + PartialEq>(
    ui: &mut egui::Ui,
    label: &str,
    field: &mut Field<U>,
    units: &[U],
    symbol: impl Fn(U) -> &'static str,
) -> bool {
    ui.horizontal_wrapped(|ui| {
        ui.label(label);
        let changed = ui
            .add(egui::TextEdit::singleline(&mut field.text).desired_width(100.0))
            .changed();
        unit_picker(ui, label, &mut field.unit, units, symbol) || changed
    })
    .inner
}

pub(super) struct BenchCalculatorUi {
    pub(super) open: bool,
    mode: Mode,
    mw: String,
    mass: Field<MassUnit>,
    amount: Field<AmountUnit>,
    molarity: Field<MolarityUnit>,
    stock: Field<MolarityUnit>,
    target: Field<MolarityUnit>,
    volume: Field<VolumeUnit>,
    mass_unit: MassUnit,
    amount_unit: AmountUnit,
    volume_unit: VolumeUnit,
    a260: A260Inputs,
    result: Option<Result<Value, String>>,
}

impl Default for BenchCalculatorUi {
    fn default() -> Self {
        Self {
            open: false,
            mode: Mode::MassToAmount,
            mw: String::new(),
            mass: Field::new(MassUnit::Ng),
            amount: Field::new(AmountUnit::Pmol),
            molarity: Field::new(MolarityUnit::Nm),
            stock: Field::new(MolarityUnit::Um),
            target: Field::new(MolarityUnit::Nm),
            volume: Field::new(VolumeUnit::Ul),
            mass_unit: MassUnit::Ng,
            amount_unit: AmountUnit::Pmol,
            volume_unit: VolumeUnit::Ul,
            a260: A260Inputs::default(),
            result: None,
        }
    }
}

impl BenchCalculatorUi {
    fn request(&self) -> Result<Request, String> {
        let mw = || parse_number(&self.mw, "molar mass");
        let volume = || self.volume.parse("final volume");
        Ok(match self.mode {
            Mode::MassToAmount => Request::MassToAmount {
                mass: self.mass.parse("mass")?,
                molar_mass_g_per_mol: mw()?,
                output_unit: self.amount_unit,
            },
            Mode::AmountToMass => Request::AmountToMass {
                amount: self.amount.parse("amount")?,
                molar_mass_g_per_mol: mw()?,
                output_unit: self.mass_unit,
            },
            Mode::MassFromMolarity => Request::MassFromMolarity {
                molarity: self.molarity.parse("molarity")?,
                final_volume: volume()?,
                molar_mass_g_per_mol: mw()?,
                output_unit: self.mass_unit,
            },
            Mode::Dilution => Request::Dilution {
                stock: self.stock.parse("stock molarity")?,
                target: self.target.parse("target molarity")?,
                final_volume: volume()?,
                output_unit: self.volume_unit,
            },
            Mode::A260 => return self.a260.request(),
        })
    }

    pub(super) fn render(&mut self, ctx: &egui::Context) {
        if !self.open {
            return;
        }
        let spec = HostedWindowSpec::new(
            "Bench calculator",
            egui::Id::unique("bench_calculator"),
            egui::vec2(440.0, 330.0),
            egui::vec2(320.0, 245.0),
        );
        let mut open = true;
        show_hosted_window(ctx, &spec, &mut open, |ui| {
            ui.small("Read-only calculations. Nothing is written to the project.");
            let before = self.mode;
            egui::ComboBox::from_id_salt("bench_calculator_mode")
                .selected_text(self.mode.label())
                .show_ui(ui, |ui| {
                    for mode in Mode::ALL {
                        ui.selectable_value(&mut self.mode, mode, mode.label());
                    }
                });
            let mut changed = before != self.mode;
            if matches!(
                self.mode,
                Mode::MassToAmount | Mode::AmountToMass | Mode::MassFromMolarity
            ) {
                changed |= ui.horizontal_wrapped(|ui| {
                    ui.label("Molar mass (g/mol)");
                    ui.add(egui::TextEdit::singleline(&mut self.mw).desired_width(100.0))
                        .on_hover_text("Use the documented molar mass of the substance. GENtle does not estimate it here.")
                        .changed()
                }).inner;
            }
            changed |= match self.mode {
                Mode::MassToAmount => {
                    field(ui, "Mass", &mut self.mass, MassUnit::ALL, MassUnit::symbol)
                }
                Mode::AmountToMass => field(
                    ui,
                    "Amount",
                    &mut self.amount,
                    AmountUnit::ALL,
                    AmountUnit::symbol,
                ),
                Mode::MassFromMolarity => field(
                    ui,
                    "Molarity",
                    &mut self.molarity,
                    MolarityUnit::ALL,
                    MolarityUnit::symbol,
                ),
                Mode::Dilution => {
                    let stock_changed = field(
                        ui,
                        "Stock molarity",
                        &mut self.stock,
                        MolarityUnit::ALL,
                        MolarityUnit::symbol,
                    );
                    field(
                        ui,
                        "Target molarity",
                        &mut self.target,
                        MolarityUnit::ALL,
                        MolarityUnit::symbol,
                    ) || stock_changed
                }
                Mode::A260 => self.a260.render(ui),
            };
            if matches!(self.mode, Mode::MassFromMolarity | Mode::Dilution) {
                changed |= field(
                    ui,
                    "Final volume",
                    &mut self.volume,
                    VolumeUnit::ALL,
                    VolumeUnit::symbol,
                );
            }
            if self.mode != Mode::A260 {
                changed |= ui
                    .horizontal_wrapped(|ui| {
                        ui.label("Result unit");
                        match self.mode {
                            Mode::MassToAmount => unit_picker(
                                ui,
                                "result_unit",
                                &mut self.amount_unit,
                                AmountUnit::ALL,
                                AmountUnit::symbol,
                            ),
                            Mode::AmountToMass | Mode::MassFromMolarity => unit_picker(
                                ui,
                                "result_unit",
                                &mut self.mass_unit,
                                MassUnit::ALL,
                                MassUnit::symbol,
                            ),
                            Mode::Dilution => unit_picker(
                                ui,
                                "result_unit",
                                &mut self.volume_unit,
                                VolumeUnit::ALL,
                                VolumeUnit::symbol,
                            ),
                            Mode::A260 => false,
                        }
                    })
                    .inner;
            }
            if changed {
                self.result = None;
            }
            if ui.button("Calculate").clicked() {
                self.result = Some(self.request().and_then(|request| {
                    GentleEngine::compute_bench_calculation(request)
                        .map(|report| report.result)
                        .map_err(|error| error.message)
                }));
            }
            match &self.result {
                Some(Ok(Value::Mass { mass })) => {
                    present(ui, "Mass", mass.value, mass.unit.symbol())
                }
                Some(Ok(Value::Amount { amount })) => {
                    present(ui, "Amount", amount.value, amount.unit.symbol())
                }
                Some(Ok(Value::Dilution {
                    stock_volume,
                    diluent_volume,
                })) => {
                    present(ui, "Stock", stock_volume.value, stock_volume.unit.symbol());
                    present(
                        ui,
                        "Diluent",
                        diluent_volume.value,
                        diluent_volume.unit.symbol(),
                    );
                }
                Some(Ok(Value::A260BulkMassConcentration {
                    concentration_ng_per_ul,
                    factor_ng_cm_per_ul,
                })) => {
                    present(
                        ui,
                        "Original sample (bulk estimate)",
                        *concentration_ng_per_ul,
                        "ng/uL",
                    );
                    ui.small(format!(
                        "NanoDrop Lite guide bulk factor: {factor_ng_cm_per_ul} ng*cm/uL"
                    ));
                }
                Some(Ok(Value::A260MolarConcentration { concentration })) => {
                    present(
                        ui,
                        "Original sample",
                        concentration.value,
                        concentration.unit.symbol(),
                    );
                    ui.small("Uses your supplied molar extinction coefficient at 260 nm.");
                }
                Some(Err(message)) => {
                    ui.label(message);
                }
                None => {}
            }
        });
        if !open {
            *self = Self::default();
        }
    }
}

fn present(ui: &mut egui::Ui, label: &str, value: f64, unit: &str) {
    let number = if value == 0.0 {
        "0".into()
    } else if (0.001..10000.0).contains(&value) {
        format!("{value:.6}")
            .trim_end_matches('0')
            .trim_end_matches('.')
            .into()
    } else {
        format!("{value:.6e}")
    };
    ui.strong(format!("{label}: {number} {unit}"));
}
