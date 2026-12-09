//! Input and result presentation for the shared bench calculator.

use crate::{
    egui_compat::{HostedWindowSpec, show_hosted_window},
    engine::GentleEngine,
};
use eframe::egui;
use gentle_protocol::bench_calculator::{
    AmountUnit, BenchCalculationRequest as Request, BenchCalculationValue as Value, MassUnit,
    MolarityUnit, Quantity, VolumeUnit,
};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    MassToAmount,
    AmountToMass,
    MassFromMolarity,
    Dilution,
}

impl Mode {
    const ALL: [Self; 4] = [
        Self::MassToAmount,
        Self::AmountToMass,
        Self::MassFromMolarity,
        Self::Dilution,
    ];

    fn label(self) -> &'static str {
        match self {
            Self::MassToAmount => "Mass to amount",
            Self::AmountToMass => "Amount to mass",
            Self::MassFromMolarity => "Mass from molarity",
            Self::Dilution => "Dilution",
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
            ui.small("Unit conversions only. Nothing is written to the project.");
            let before = self.mode;
            egui::ComboBox::from_id_salt("bench_calculator_mode")
                .selected_text(self.mode.label())
                .show_ui(ui, |ui| {
                    for mode in Mode::ALL {
                        ui.selectable_value(&mut self.mode, mode, mode.label());
                    }
                });
            let mut changed = before != self.mode;
            if self.mode != Mode::Dilution {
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
                    }
                })
                .inner;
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
