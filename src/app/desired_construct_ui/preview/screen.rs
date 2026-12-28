//! One transient, explicitly requested screen of the component's forward source.

use super::{ComponentKnowledge, DesiredComponent, GentleEngine, MAX_SOURCE_BYTES, Ui, egui};
use crate::runtime_status::{RuntimeStatusFrameKind, runtime_status_registry};
use gentle_protocol::negative_design::{
    NegativeDesignCartoonStatus, NegativeDesignPreviewReport, NegativeDesignPreviewRequest,
    NegativeDesignTarget, NegativeDesignTopology, REQUEST_SCHEMA,
    project_negative_design_cartoon_status,
};
use std::sync::mpsc::{self, TryRecvError};

#[derive(Default)]
pub(super) struct Panel {
    policy: String,
    state: State,
}

#[derive(Default)]
enum State {
    #[default]
    Idle,
    Running {
        digest: String,
        receiver: mpsc::Receiver<Result<NegativeDesignPreviewReport, String>>,
    },
    Complete(Box<NegativeDesignPreviewReport>),
    Error(String),
}

fn request(
    engine: &GentleEngine,
    component: &DesiredComponent,
    policy: &str,
) -> Result<NegativeDesignPreviewRequest, String> {
    if policy.len() > MAX_SOURCE_BYTES {
        return Err("Paste a policy no larger than 1 MiB.".into());
    }
    let target = match &component.knowledge {
        ComponentKnowledge::ExactSequence { sequence } => NegativeDesignTarget::InlineSequence {
            sequence_text: sequence.clone(),
            topology: NegativeDesignTopology::Linear,
            id_hint: Some(component.id.clone()),
        },
        ComponentKnowledge::ProjectSequence { seq_id } => {
            if seq_id.trim() != seq_id || seq_id.is_empty() {
                return Err("Select an exact project ID without surrounding whitespace.".into());
            }
            let dna = engine
                .state()
                .sequences
                .get(seq_id)
                .ok_or("Source no longer available.")?;
            if dna.len() > MAX_SOURCE_BYTES || engine.sequence_kind(seq_id) != Some("dna") {
                return Err("Choose a DNA source up to 1 MiB for interactive inspection.".into());
            }
            NegativeDesignTarget::LoadedSequence {
                seq_id: seq_id.clone(),
                span_start_0based: None,
                span_end_0based_exclusive: None,
            }
        }
        _ => return Err("No fixed source to inspect.".into()),
    };
    Ok(NegativeDesignPreviewRequest {
        schema: REQUEST_SCHEMA.into(),
        target,
        policy: serde_json::from_str(policy).map_err(|e| format!("Invalid policy JSON: {e}"))?,
    })
}

impl Panel {
    fn start(
        &self,
        ctx: &egui::Context,
        component: &DesiredComponent,
        engine: &GentleEngine,
    ) -> Result<State, String> {
        let prepared = engine
            .prepare_negative_design_preview(request(engine, component, &self.policy)?)
            .map_err(|e| e.to_string())?;
        let digest = prepared.candidate_sha256();
        let (sender, receiver) = mpsc::channel();
        let ctx = ctx.clone();
        std::thread::Builder::new()
            .name("component-source-screen".into())
            .spawn(move || {
                let _frame = runtime_status_registry().push(
                    RuntimeStatusFrameKind::BackgroundJob,
                    "Screen component source",
                );
                let _ = sender.send(prepared.run().map_err(|e| e.to_string()));
                ctx.request_repaint();
            })
            .map_err(|e| format!("Cannot start source screen: {e}"))?;
        Ok(State::Running { digest, receiver })
    }

    fn poll(&mut self) {
        let State::Running { digest, receiver } = &self.state else {
            return;
        };
        self.state = match receiver.try_recv() {
            Err(TryRecvError::Empty) => return,
            Err(TryRecvError::Disconnected) => {
                State::Error("Screen stopped without a result.".into())
            }
            Ok(Err(message)) => State::Error(message),
            Ok(Ok(report)) => {
                let status = project_negative_design_cartoon_status(Some(digest), Some(&report));
                if report.scan_complete
                    && matches!(
                        status,
                        NegativeDesignCartoonStatus::ScreenedFindingsDetected
                            | NegativeDesignCartoonStatus::ScreenedNoHitsInBoundScreens
                    )
                {
                    State::Complete(Box::new(report))
                } else {
                    State::Error("Incomplete screen or mismatched source. Run again.".into())
                }
            }
        };
    }

    pub(super) fn show(
        &mut self,
        ui: &mut Ui,
        component: &DesiredComponent,
        engine: &GentleEngine,
    ) {
        ui.small("Forward source only, not the assembled construct. Paste the policy object from a negative-design request.");
        if ui
            .add(
                egui::TextEdit::multiline(&mut self.policy)
                    .desired_width(f32::INFINITY)
                    .desired_rows(3)
                    .hint_text("Policy JSON: policy_id, rules or catalogs, max_reported_findings"),
            )
            .changed()
        {
            // Dropping the receiver also discards a late result for the previous policy.
            self.state = State::Idle;
        }
        self.poll();
        if matches!(self.state, State::Running { .. }) {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label("Screening source...");
                if ui.button("Stop waiting").clicked() {
                    self.state = State::Idle;
                }
            });
            return;
        }
        if ui
            .add_enabled(
                !self.policy.trim().is_empty(),
                egui::Button::new("Run screen"),
            )
            .clicked()
        {
            self.state = self
                .start(ui.ctx(), component, engine)
                .unwrap_or_else(State::Error);
        }
        match &self.state {
            State::Running { .. } => ui.ctx().request_repaint(),
            State::Idle => {
                ui.small("Source not screened.");
            }
            State::Error(message) => {
                ui.colored_label(ui.visuals().error_fg_color, message);
            }
            State::Complete(report) => {
                let topology = match report.topology {
                    NegativeDesignTopology::Linear => "linear",
                    NegativeDesignTopology::Circular => "circular",
                };
                ui.label(format!(
                    "{} | {} bp, {topology} | Policy: {}",
                    report.candidate_id,
                    report.candidate_length_bp,
                    report.request.policy.policy_id
                ));
                if report.no_hits_in_bound_screens {
                    ui.label("No hits under this policy only. Other effects are not excluded.");
                } else {
                    ui.label(format!(
                        "Motif hits: {} | Rule findings: {}",
                        report.total_motif_finding_count, report.total_rule_finding_count
                    ));
                }
                if report.reported_findings_truncated {
                    ui.small("The report limits individual findings. Totals include all hits.");
                }
                ui.small(
                    "This check does not establish biological neutrality or change readiness.",
                );
                if ui
                    .button("Copy screen report")
                    .on_hover_text("Includes the request and any pasted DNA.")
                    .clicked()
                    && let Ok(json) = serde_json::to_string_pretty(report)
                {
                    ui.ctx().copy_text(json);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{Panel as PreviewHarness, inline, project};
    use super::*;

    // Explicit, synthetic policy chosen to distinguish these two test sources only.
    const POLICY: &str =
        r#"{"policy_id":"test","rules":{"max_homopolymer_bp":1},"max_reported_findings":1}"#;

    #[test]
    fn component_previews_screen_matches_engine_for_inline_and_circular_project_sources() {
        let project = project();
        let mut engine = project.write().unwrap();
        engine
            .state_mut()
            .sequences
            .get_mut("shared")
            .unwrap()
            .set_circular(true);
        let before = serde_json::to_value(engine.state()).unwrap();
        let revision = engine.execution_revision();
        let mut component = inline("ac gt");
        let panel = Panel {
            policy: POLICY.into(),
            ..Default::default()
        };
        for loaded in [false, true] {
            if loaded {
                component.knowledge = ComponentKnowledge::ProjectSequence {
                    seq_id: "shared".into(),
                };
            }
            let expected = engine
                .preview_negative_design(request(&engine, &component, POLICY).unwrap())
                .unwrap();
            let state = panel
                .start(&egui::Context::default(), &component, &engine)
                .unwrap();
            let State::Running { digest, receiver } = state else {
                panic!("no worker")
            };
            // The worker needs neither the live engine nor its lock.
            let actual = receiver.recv().unwrap().unwrap();
            assert_eq!(digest, actual.candidate_sha256);
            assert_eq!(actual, expected);
            assert_eq!(actual.topology == NegativeDesignTopology::Circular, loaded);
            assert_eq!(actual.reported_findings_truncated, loaded);
            assert_eq!(actual.no_hits_in_bound_screens, !loaded);
        }
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.execution_revision(), revision);
        assert_eq!(engine.journal_len(), 0);
    }

    #[test]
    fn component_previews_screen_rejects_missing_sources_and_bad_input() {
        let engine = GentleEngine::new();
        let mut component = inline("ACGT");
        assert!(request(&engine, &component, "{}").is_err());
        component.knowledge = ComponentKnowledge::default();
        assert!(request(&engine, &component, POLICY).is_err());
        for id in [" shared ", "missing"] {
            component.knowledge = ComponentKnowledge::ProjectSequence { seq_id: id.into() };
            assert!(request(&engine, &component, POLICY).is_err());
        }
    }

    #[test]
    fn component_previews_screen_never_promotes_stale_or_incomplete_results() {
        let engine = GentleEngine::new();
        let report = engine
            .preview_negative_design(request(&engine, &inline("ACGT"), POLICY).unwrap())
            .unwrap();
        let mut panel = Panel::default();
        for (complete, same, accepted) in [
            (true, true, true),
            (true, false, false),
            (false, true, false),
        ] {
            let (sender, receiver) = mpsc::channel();
            let digest = if same {
                report.candidate_sha256.clone()
            } else {
                "stale".into()
            };
            panel.state = State::Running { digest, receiver };
            let mut answer = report.clone();
            answer.scan_complete = complete;
            sender.send(Ok(answer)).unwrap();
            panel.poll();
            assert_eq!(matches!(panel.state, State::Complete(_)), accepted);
        }
    }

    #[test]
    fn component_previews_screen_stop_waiting_discards_a_late_answer() {
        let engine = project();
        let component = inline("ACGT");
        let report = {
            let guard = engine.read().unwrap();
            guard
                .preview_negative_design(request(&guard, &component, POLICY).unwrap())
                .unwrap()
        };
        let mut harness = PreviewHarness::default();
        harness.click(&component, &engine, "Screen source");
        // Hold the answer until after the real button press and release.
        let (sender, receiver) = mpsc::channel();
        harness.screen().policy = POLICY.into();
        harness.screen().state = State::Running {
            digest: report.candidate_sha256.clone(),
            receiver,
        };
        harness.click(&component, &engine, "Stop waiting");
        assert!(sender.send(Ok(report)).is_err());
        let panel = harness.screen();
        panel.poll();
        assert!(matches!(panel.state, State::Idle));
        assert_eq!(panel.policy, POLICY);
        assert_eq!(engine.read().unwrap().journal_len(), 0);
    }
}
