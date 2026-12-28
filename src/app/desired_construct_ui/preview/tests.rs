//! Synthetic sources only. The inline display ID deliberately matches a project record.

use super::*;
use crate::{dna_sequence::DNAsequence, engine::ProjectState};

pub(super) fn project() -> Arc<RwLock<GentleEngine>> {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "shared".into(),
        DNAsequence::from_sequence("GGCCGGCC").unwrap(),
    );
    Arc::new(RwLock::new(GentleEngine::from_state(state)))
}

pub(super) fn inline(sequence: &str) -> DesiredComponent {
    DesiredComponent {
        id: "shared".into(),
        knowledge: ComponentKnowledge::ExactSequence {
            sequence: sequence.into(),
        },
        ..Default::default()
    }
}

#[derive(Default)]
pub(super) struct Panel {
    ctx: egui::Context,
    active: Option<ComponentPreview>,
}

impl Panel {
    fn frame(
        &mut self,
        component: &DesiredComponent,
        engine: &Arc<RwLock<GentleEngine>>,
        events: Vec<egui::Event>,
    ) -> Vec<(String, egui::Pos2)> {
        let output = self.ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(480.0, 480.0),
                )),
                events,
                ..Default::default()
            },
            |ui| show(ui, component, engine, &mut self.active),
        );
        let labels = output
            .shapes
            .iter()
            .filter_map(|s| match &s.shape {
                egui::Shape::Text(t) => {
                    Some((t.galley.job.text.clone(), t.pos + t.galley.size() * 0.5))
                }
                _ => None,
            })
            .collect();
        output.drop_without_applying_deltas();
        labels
    }

    pub(super) fn click(
        &mut self,
        component: &DesiredComponent,
        engine: &Arc<RwLock<GentleEngine>>,
        label: &str,
    ) {
        let pos = self
            .frame(component, engine, vec![])
            .into_iter()
            .find(|(text, _)| text == label)
            .unwrap_or_else(|| panic!("missing {label}"))
            .1;
        for pressed in [true, false] {
            self.frame(
                component,
                engine,
                vec![
                    egui::Event::PointerMoved(pos),
                    egui::Event::PointerButton {
                        pos,
                        button: egui::PointerButton::Primary,
                        pressed,
                        modifiers: egui::Modifiers::NONE,
                    },
                ],
            );
        }
    }

    pub(super) fn screen(&mut self) -> &mut screen::Panel {
        let Content::Screen(screen) = &mut self.active.as_mut().unwrap().content else {
            panic!("expected a source screen");
        };
        screen
    }

    fn chart(&self) -> &Result<(DotplotPreviewSource, Chart), String> {
        let Content::Chart(_, result) = &self.active.as_ref().unwrap().content else {
            panic!("expected a chart");
        };
        result
    }

    fn result(&self) -> &(DotplotPreviewSource, Chart) {
        self.chart().as_ref().unwrap()
    }
}

#[test]
fn component_previews_keep_inline_identity_and_leave_project_and_journal_unchanged() {
    let engine = project();
    let snapshot = || {
        let guard = engine.read().unwrap();
        (
            serde_json::to_value(guard.state()).unwrap(),
            guard.execution_revision(),
            guard.structural_revision(),
            guard.mutation_revision(),
            guard.journal_len(),
            guard.undo_available(),
            guard.redo_available(),
        )
    };
    let before = snapshot();
    let mut panel = Panel::default();
    let mut component = inline("atgC \nATGCATGC");
    panel.click(&component, &engine, "Dotplot");
    let (
        source,
        Chart::Dotplot {
            matches, texture, ..
        },
    ) = panel.result()
    else {
        panic!("no dotplot")
    };
    assert_eq!(source.seq_id, None);
    assert_eq!(source.length_bp, 12);
    assert_eq!(texture.resolution(), [7, 7]);
    assert_eq!(*matches, 13);
    let digest = source.span_sha256.clone();
    panel.click(&component, &engine, "Composition");
    let (source, Chart::Composition(track)) = panel.result() else {
        panic!("no composition")
    };
    assert_eq!(source.seq_id, None);
    assert_eq!(source.span_sha256, digest);
    assert!(track.track_id.is_empty());
    assert_eq!(track.bins.iter().map(|b| b.score).sum::<f64>(), 6.0);

    component.knowledge = ComponentKnowledge::ProjectSequence {
        seq_id: "shared".into(),
    };
    panel.frame(&component, &engine, vec![]);
    assert!(panel.active.is_none());
    for label in ["Composition", "Dotplot"] {
        panel.click(&component, &engine, label);
        assert_eq!(panel.result().0.seq_id.as_deref(), Some("shared"));
        assert_eq!(panel.result().0.length_bp, 8);
        assert_ne!(panel.result().0.span_sha256, digest);
    }
    panel.click(&component, &engine, "Dotplot");
    assert!(panel.active.is_none());
    assert_eq!(snapshot(), before);
}

#[test]
fn component_previews_drop_stale_sources_and_errors_before_painting() {
    let engine = project();
    let mut panel = Panel::default();
    let mut component = inline("AAAATTTT");
    panel.click(&component, &engine, "Composition");
    assert!(panel.active.is_some());
    component = inline("AAAA-TTT");
    panel.frame(&component, &engine, vec![]);
    assert!(panel.active.is_none());
    panel.click(&component, &engine, "Dotplot");
    assert!(
        panel
            .chart()
            .as_ref()
            .is_err_and(|e| e.contains("ungapped"))
    );
    component.knowledge = ComponentKnowledge::default();
    assert!(panel.frame(&component, &engine, vec![]).is_empty());
    assert!(panel.active.is_none());

    component.knowledge = ComponentKnowledge::ProjectSequence {
        seq_id: "shared".into(),
    };
    panel.click(&component, &engine, "Composition");
    assert!(panel.active.is_some());
    panel.frame(&component, &project(), vec![]);
    assert!(
        panel.active.is_none(),
        "equal IDs do not identify a project"
    );
    panel.click(&component, &engine, "Dotplot");
    engine.write().unwrap().state_mut().sequences.clear();
    panel.frame(&component, &engine, vec![]);
    assert!(panel.active.is_none());
    panel.click(&component, &engine, "Composition");
    assert!(panel.chart().is_err());
}

#[test]
fn component_previews_screen_invalidates_on_edit_or_in_place_project_replacement() {
    let engine = project();
    let mut panel = Panel::default();
    let mut component = inline("ACGT");
    panel.click(&component, &engine, "Screen source");
    assert!(
        panel
            .frame(&component, &engine, vec![])
            .iter()
            .any(|(label, _)| label == "Source not screened.")
    );
    component.orientation = ComponentOrientation::Reverse;
    panel.frame(&component, &engine, vec![]);
    assert!(panel.active.is_none());
    panel.click(&component, &engine, "Screen source");
    component.knowledge = ComponentKnowledge::ProjectSequence {
        seq_id: "shared".into(),
    };
    panel.frame(&component, &engine, vec![]);
    assert!(panel.active.is_none());
    panel.click(&component, &engine, "Screen source");
    let state = engine.read().unwrap().state().clone();
    *engine.write().unwrap() = GentleEngine::from_state(state);
    panel.frame(&component, &engine, vec![]);
    assert!(panel.active.is_none());
}

#[test]
fn component_previews_bound_dense_plots_and_keep_the_final_composition_bin() {
    let ctx = egui::Context::default();
    let engine = GentleEngine::new();
    let component = inline(&"A".repeat(1000));
    let (
        _,
        Chart::Dotplot {
            texture,
            matches,
            truncated,
            ..
        },
    ) = inspect(&ctx, &engine, &component, Kind::Dotplot).unwrap()
    else {
        panic!("no dotplot")
    };
    assert!(!truncated);
    assert_eq!(texture.resolution(), [332, 332]);
    assert_eq!(matches, 332 * 332);
    let (_, Chart::Composition(track)) =
        inspect(&ctx, &engine, &component, Kind::Composition).unwrap()
    else {
        panic!("no composition")
    };
    let last = track.bins.last().unwrap();
    assert_eq!((last.start_0based, last.end_0based_exclusive), (990, 1000));
}

#[test]
fn component_previews_never_resolve_a_different_trimmed_project_id() {
    let engine = project();
    let mut guard = engine.write().unwrap();
    guard
        .state_mut()
        .sequences
        .insert(" shared ".into(), DNAsequence::from_sequence("T").unwrap());
    let component = DesiredComponent {
        knowledge: ComponentKnowledge::ProjectSequence {
            seq_id: " shared ".into(),
        },
        ..Default::default()
    };
    for kind in [Kind::Dotplot, Kind::Composition] {
        assert!(inspect(&egui::Context::default(), &guard, &component, kind).is_err());
    }
}
