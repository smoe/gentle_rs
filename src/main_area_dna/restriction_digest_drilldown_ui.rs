//! Window-local band focus and read-only fragment-map publication.

use super::egui;
use std::sync::{Arc, Mutex, mpsc};

type PreviewImage = Result<(usize, Arc<[u8]>), String>;

#[derive(Debug, Default)]
pub(super) struct DigestDrilldown {
    pub(super) band: Option<usize>,
    pending: Option<Mutex<mpsc::Receiver<PreviewImage>>>,
    image: Option<PreviewImage>,
}

impl Clone for DigestDrilldown {
    fn clone(&self) -> Self {
        Self {
            band: self.band,
            pending: None,
            image: self.image.clone(),
        }
    }
}

impl DigestDrilldown {
    pub(super) fn clear_map(&mut self, ctx: &egui::Context, uri: &str) {
        self.pending = None;
        if self.image.take().is_some() {
            ctx.forget_image(uri);
        }
    }

    pub(super) fn pending(&self) -> bool {
        self.pending.is_some()
    }

    pub(super) fn fail(&mut self, error: String) {
        self.image = Some(Err(error));
    }

    pub(super) fn generate(
        &mut self,
        ctx: &egui::Context,
        uri: &str,
        number: usize,
        render: impl FnOnce() -> Result<String, String> + Send + 'static,
    ) {
        self.clear_map(ctx, uri);
        let (tx, rx) = mpsc::channel();
        let ctx = ctx.clone();
        let viewport = ctx.viewport_id();
        match std::thread::Builder::new()
            .name("digest-fragment-map".into())
            .spawn(move || {
                let _ = tx.send(render().map(|svg| (number, Arc::from(svg.into_bytes()))));
                ctx.request_repaint_of(viewport);
            }) {
            Ok(_) => self.pending = Some(Mutex::new(rx)),
            Err(error) => self.fail(format!("Could not start fragment-map preview: {error}")),
        }
    }

    pub(super) fn show_map(&mut self, ui: &mut egui::Ui, uri: &str) {
        if let Some(task) = &mut self.pending {
            match task.get_mut().unwrap().try_recv() {
                Ok(result) => {
                    self.pending = None;
                    ui.ctx().forget_image(uri);
                    self.image = Some(result);
                }
                Err(mpsc::TryRecvError::Disconnected) => {
                    self.pending = None;
                    self.fail("Fragment-map preview stopped".into());
                }
                Err(mpsc::TryRecvError::Empty) => {}
            }
        }
        if self.pending.is_some() {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label("Rendering the predicted fragment map");
            });
        }
        let mut close = false;
        match &self.image {
            Some(Ok((number, bytes))) => {
                ui.strong(format!("Predicted map: Fragment {number}"));
                ui.add(
                    egui::Image::from_bytes(uri.to_owned(), bytes.clone())
                        .max_width(ui.available_width())
                        .max_height(420.0)
                        .shrink_to_fit(),
                );
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Copy shown Fragment Map SVG").clicked() {
                        ui.ctx()
                            .copy_text(String::from_utf8_lossy(bytes).into_owned());
                    }
                    close = ui.button("Close fragment map").clicked();
                });
            }
            Some(Err(error)) => {
                ui.label(error);
            }
            None => {}
        }
        if close {
            self.clear_map(ui.ctx(), uri);
        }
    }
}
