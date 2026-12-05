//! Nonblocking save picker for explicit SnapGene export formats.

use super::MainAreaDna;
use crate::{
    app::native_file_picker::{FileSelection, native_file_sheet_available, poll_file_selection},
    engine::{ExportFormat, GentleEngine, Operation},
};
use eframe::egui;
use std::{
    fmt,
    sync::{Arc, Mutex, RwLock, Weak},
    task::Poll,
};

struct Pending {
    engine: Weak<RwLock<GentleEngine>>,
    seq_id: String,
    format: Format,
    selection: Mutex<FileSelection>,
}

#[derive(Clone, Copy)]
enum Format {
    GenBank,
    Dna,
}

impl Format {
    fn label(self) -> &'static str {
        match self {
            Self::GenBank => "GenBank (SnapGene)",
            Self::Dna => "SnapGene DNA",
        }
    }

    fn extensions(self) -> &'static [&'static str] {
        match self {
            Self::GenBank => &["gb", "gbk", "genbank"],
            Self::Dna => &["dna"],
        }
    }

    fn operation_format(self) -> ExportFormat {
        match self {
            Self::GenBank => ExportFormat::GenBankSnapGene,
            Self::Dna => ExportFormat::SnapGeneDna,
        }
    }
}

#[derive(Default)]
pub(super) struct ExportPicker(Option<Pending>);

impl Clone for ExportPicker {
    fn clone(&self) -> Self {
        Self::default()
    }
}

impl fmt::Debug for ExportPicker {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("ExportPicker")
            .field("pending", &self.is_pending())
            .finish()
    }
}

impl ExportPicker {
    pub(super) fn is_pending(&self) -> bool {
        self.0.is_some()
    }
}

impl MainAreaDna {
    pub(super) fn render_snapgene_exports(&mut self, ui: &mut egui::Ui) {
        ui.menu_button("Export for SnapGene", |ui| {
            for format in [Format::GenBank, Format::Dna] {
                if ui
                    .add_enabled(
                        !self.snapgene_export.is_pending(),
                        egui::Button::new(format!("{}...", format.label())),
                    )
                    .clicked()
                {
                    ui.close();
                    self.choose_snapgene_export(ui.ctx(), format);
                }
            }
        });
    }

    fn choose_snapgene_export(&mut self, ctx: &egui::Context, format: Format) {
        let (Some(engine), Some(seq_id)) = (&self.engine, &self.seq_id) else {
            self.op_status = "No project sequence to export".into();
            return;
        };
        if self.snapgene_export.is_pending() {
            return;
        }
        let stem = Self::sanitize_export_name_component(seq_id, "sequence");
        let selection: FileSelection = Box::pin(async move {
            if !native_file_sheet_available() {
                return Err("Cannot open the save dialog without a native window");
            }
            let filename = match format {
                Format::GenBank => format!("{stem}.snapgene.gb"),
                Format::Dna => format!("{stem}.dna"),
            };
            let selected = rfd::AsyncFileDialog::new()
                .set_file_name(filename)
                .add_filter(format.label(), format.extensions())
                .save_file()
                .await;
            Ok(selected.map(|file| file.path().to_path_buf()))
        });
        self.snapgene_export.0 = Some(Pending {
            engine: Arc::downgrade(engine),
            seq_id: seq_id.clone(),
            format,
            selection: Mutex::new(selection),
        });
        ctx.request_repaint();
    }

    pub(super) fn poll_snapgene_export(&mut self, ctx: &egui::Context) {
        let Some(pending) = self.snapgene_export.0.as_mut() else {
            return;
        };
        let ready = poll_file_selection(ctx, pending.selection.get_mut().unwrap());
        let Poll::Ready(selected) = ready else { return };
        let pending = self.snapgene_export.0.take().unwrap();
        if self.seq_id.as_ref() != Some(&pending.seq_id)
            || !self.engine.as_ref().is_some_and(|engine| {
                pending
                    .engine
                    .upgrade()
                    .is_some_and(|original| Arc::ptr_eq(&original, engine))
            })
        {
            self.op_status = "Sequence context changed; export canceled".into();
            return;
        }
        match selected {
            Ok(Some(path)) => {
                let Some(path) = path.to_str() else {
                    self.op_status = "GENtle cannot export to a non-UTF-8 path".into();
                    return;
                };
                self.apply_operation_with_feedback(Operation::SaveFile {
                    seq_id: pending.seq_id,
                    path: path.into(),
                    format: pending.format.operation_format(),
                });
            }
            Ok(None) => self.op_status = "SnapGene export canceled".into(),
            Err(error) => self.op_status = error.into(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{dna_sequence::DNAsequence, engine::ProjectState};

    #[test]
    fn annotated_format_parity_snapgene_genbank_picker_preserves_format_and_context() {
        let dna = DNAsequence::from_sequence("ACGTACGT").unwrap();
        let mut state = ProjectState::default();
        state.sequences.insert("toy".into(), dna.clone());
        let engine = Arc::new(RwLock::new(GentleEngine::from_state(state.clone())));
        let mut area = MainAreaDna::new(dna, Some("toy".into()), Some(engine.clone()));
        let ctx = egui::Context::default();
        let dir = tempfile::tempdir().unwrap();
        let output = dir.path().join("toy.gb");

        let selection = |path, format| Pending {
            engine: Arc::downgrade(&engine),
            seq_id: "toy".into(),
            format,
            selection: Mutex::new(Box::pin(async move { Ok(path) })),
        };
        area.snapgene_export.0 = Some(selection(None, Format::GenBank));
        area.poll_snapgene_export(&ctx);
        assert!(!area.snapgene_export.is_pending());
        assert!(!output.exists());

        area.engine = Some(Arc::new(RwLock::new(GentleEngine::from_state(state))));
        area.snapgene_export.0 = Some(selection(Some(output.clone()), Format::GenBank));
        area.poll_snapgene_export(&ctx);
        assert!(!output.exists());

        area.engine = Some(engine.clone());
        area.snapgene_export.0 = Some(selection(Some(output.clone()), Format::GenBank));
        area.poll_snapgene_export(&ctx);
        let text = std::fs::read_to_string(output).unwrap();
        assert!(
            text.lines()
                .next()
                .unwrap()
                .starts_with("LOCUS       Exported")
        );
        let output = dir.path().join("toy.dna");
        area.snapgene_export.0 = Some(selection(Some(output.clone()), Format::Dna));
        area.poll_snapgene_export(&ctx);
        let snapshot = snapgene_reader::parse_path(output).unwrap();
        assert_eq!(snapshot.dna.sequence, "ACGTACGT");
    }
}
