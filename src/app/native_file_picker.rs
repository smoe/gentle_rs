//! Nonblocking native picker polling and the macOS sheet precondition.

use eframe::egui;
use std::{
    future::Future,
    path::PathBuf,
    pin::Pin,
    sync::Arc,
    task::{Context, Poll, Wake, Waker},
};

pub(crate) type FileSelectionResult = Result<Option<PathBuf>, &'static str>;
pub(crate) type FileSelection = Pin<Box<dyn Future<Output = FileSelectionResult> + Send>>;

#[cfg(target_os = "macos")]
pub(crate) fn native_file_sheet_available() -> bool {
    let Some(main_thread) = objc2::MainThreadMarker::new() else {
        return false;
    };
    let app = objc2_app_kit::NSApplication::sharedApplication(main_thread);
    // rfd 0.18 falls back to runModal unless both conditions hold.
    app.isRunning() && (app.mainWindow().is_some() || app.windows().firstObject().is_some())
}

#[cfg(not(target_os = "macos"))]
pub(crate) fn native_file_sheet_available() -> bool {
    true
}

struct RepaintFileDialog(egui::Context, egui::ViewportId);

impl Wake for RepaintFileDialog {
    fn wake(self: Arc<Self>) {
        self.wake_by_ref();
    }

    fn wake_by_ref(self: &Arc<Self>) {
        self.0.request_repaint_of(self.1);
    }
}

pub(crate) fn poll_file_selection(
    ctx: &egui::Context,
    selection: &mut FileSelection,
) -> Poll<FileSelectionResult> {
    let waker = Waker::from(Arc::new(RepaintFileDialog(ctx.clone(), ctx.viewport_id())));
    selection.as_mut().poll(&mut Context::from_waker(&waker))
}
