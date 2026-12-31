# Task: Gene Set Comparison UI Integration (G1/G2)

**Status**: Planning  
**Priority**: High (Roadmap Item #1 - Gene Set Features)  
**Estimated effort**: 4-6 hours  
**Created**: 2026-12-29  
**Related**: Journal Probe Benchmark (completed 2026-12-28)

## Objective

Integrate the newly implemented Gene Set comparison features (G1: background inspection, G2: group comparison) into the GUI, providing users with visual access to gene set analysis workflows.

## Background

Recent commits (2026-12-29) implemented engine-level support for:
- **G1**: `InspectGeneSetBackground` - compares foreground/background gene sets
- **G2**: `InspectGeneSetGroups` - compares gene groups with counts and optional enrichment
- **G2.1**: Resolution binding to prepared gene index
- **G3**: Optional hypergeometric overrepresentation tests
- **G4**: Local functional group catalog comparison
- **G6**: Derive selection/background from limma results
- **G7**: Read-only heatmap comparison

The engine operations exist and are tested, but GUI integration is incomplete.

## Current State

### Engine Operations (✅ Complete)
- `Operation::InspectGeneSetBackground` - implemented and tested
- `Operation::InspectGeneSetGroups` - implemented and tested
- Shell commands available: `gene-sets check-background`, `gene-sets compare-groups`
- MCP operations available via `op` route

### GUI State (⚠️ Partial)
- `src/app/gene_set_groups_ui.rs` exists (960 lines)
- `comparison()` function renders G2 reports
- `overview()` and `detail()` functions show group counts
- **Missing**: G1 background inspection UI
- **Missing**: Integration with main gene set inspector
- **Missing**: Workflow guidance for users

## Implementation Plan

### Phase 1: G1 Background Inspection UI (2-3 hours)

**Goal**: Add UI for `InspectGeneSetBackground` operation

**Tasks**:
1. Add background inspection form to Gene Set Inspector dialog
2. Create input fields for foreground/background resolution IDs
3. Add "Check Background" button
4. Display results with context comparison status
5. Show overlap analysis and diagnostics

**Files to modify**:
- `src/app/gene_set_ui.rs` - Add background inspection section
- `src/app/gene_set_background_ui.rs` - New file for G1 UI (if needed)

**UI Elements**:
```
┌─────────────────────────────────────────┐
│ Background Inspection (G1)              │
├─────────────────────────────────────────┤
│ Foreground: [Resolution ID________]     │
│ Background: [Resolution ID________]     │
│                                         │
│ [Check Background]                     │
├─────────────────────────────────────────┤
│ Results:                                │
│ - Context: matching/incomplete/etc.     │
│ - Overlap: X of Y genes                 │
│ - Diagnostics: [expandable]             │
└─────────────────────────────────────────┘
```

**Expected behavior**:
- User enters two resolution IDs (or loads from files)
- Click "Check Background"
- Engine executes `InspectGeneSetBackground`
- Display comparison status (matching/incompatible/invalid)
- Show ID overlap if applicable
- Display diagnostics and warnings

### Phase 2: G2 Group Comparison Integration (1-2 hours)

**Goal**: Integrate existing G2 comparison into main workflow

**Tasks**:
1. Add "Compare Groups" button to Gene Set Inspector
2. Link to existing `gene_set_groups_ui.rs` implementation
3. Add workflow guidance (when to use G1 vs G2)
4. Ensure proper state management between views

**Files to modify**:
- `src/app/gene_set_ui.rs` - Add comparison launcher
- `src/app/gene_set_groups_ui.rs` - Verify integration

**UI Flow**:
```
Gene Set Inspector
  ├─ Resolve Gene Set (existing)
  ├─ Check Background (G1 - new)
  └─ Compare Groups (G2 - integrate existing)
```

### Phase 3: Workflow Documentation (1 hour)

**Goal**: Add inline help and documentation

**Tasks**:
1. Add tooltip explanations for G1 vs G2
2. Add example workflows
3. Document when to use each feature
4. Add links to CLI documentation

**Documentation points**:
- **G1 (Background Inspection)**: Use when you want to verify that your foreground genes are a valid subset of your background (e.g., "Are my differentially expressed genes a subset of all assayed genes?")
- **G2 (Group Comparison)**: Use when you want to know which functional groups are represented in your selection (e.g., "Which GO terms are enriched in my gene list?")

## Technical Details

### G1 Operation Structure

```rust
Operation::InspectGeneSetBackground {
    foreground: Source::ResolutionId("fg-123".to_string()),
    background: Source::ResolutionId("bg-456".to_string()),
}
```

**Result**: `GeneSetBackgroundReport` with:
- Context comparison (matching/incomplete/incompatible/invalid)
- ID overlap analysis
- Diagnostics and warnings

### G2 Operation Structure

```rust
Operation::InspectGeneSetGroups {
    foreground: Some(Source::ResolutionId("fg-123".to_string())),
    background: Some(Source::ResolutionId("bg-456".to_string())),
    groups: vec![/* group definitions */],
    enrichment: Some(GeneSetEnrichmentMethod::HypergeometricBh),
    format: GeneSetGroupFormat::Json,
}
```

**Result**: `GeneSetGroupsReport` with:
- Per-group counts (foreground/background)
- Optional enrichment statistics
- Status and diagnostics

## Implementation Steps

### Step 1: Add Background Inspection to Inspector Dialog

```rust
// In src/app/gene_set_ui.rs, in render_gene_set_inspector_contents()

ui.heading("Background Inspection (G1)");
ui.label("Verify that your selection is a valid subset of the background.");

let mut fg_id = self.background_fg_input.clone();
let mut bg_id = self.background_bg_input.clone();

ui.horizontal(|ui| {
    ui.label("Foreground:");
    ui.text_edit_singleline(&mut fg_id);
});

ui.horizontal(|ui| {
    ui.label("Background:");
    ui.text_edit_singleline(&mut bg_id);
});

if ui.button("Check Background").clicked() {
    // Execute InspectGeneSetBackground operation
    self.start_background_inspection(fg_id, bg_id);
}

if let Some(report) = &self.background_report {
    self.render_background_report(ui, report);
}
```

### Step 2: Add State Management

```rust
// In GeneSetInspectorUiState struct
pub(super) struct GeneSetInspectorUiState {
    // ... existing fields ...
    
    // Background inspection (G1)
    background_fg_input: String,
    background_bg_input: String,
    background_report: Option<GeneSetBackgroundReport>,
    background_pending: Option<mpsc::Receiver<Outcome>>,
}
```

### Step 3: Add Worker Thread for Background Inspection

```rust
fn start_background_inspection(&mut self, fg: String, bg: String) {
    let engine = self.engine.clone();
    let op = Operation::InspectGeneSetBackground {
        foreground: Source::ResolutionId(fg),
        background: Source::ResolutionId(bg),
    };
    
    self.background_pending = Some(group_worker(
        "gene-set-background-check",
        "Check gene set background",
        move || {
            crate::background_engine::execute_read_only_operation_on_engine_snapshot(
                &engine,
                op,
            )
            .map_err(|e| e.message)
        },
    ));
}
```

### Step 4: Render Background Report

```rust
fn render_background_report(&mut self, ui: &mut Ui, report: &GeneSetBackgroundReport) {
    ui.separator();
    ui.strong("Background Check Results");
    
    // Context comparison
    match report.context_comparison {
        ContextComparison::Matching => {
            ui.colored_label(egui::Color32::GREEN, "✓ Contexts match");
        }
        ContextComparison::Incomplete => {
            ui.colored_label(egui::Color32::YELLOW, "⚠ Incomplete context declarations");
        }
        ContextComparison::Incompatible => {
            ui.colored_label(egui::Color32::RED, "✗ Incompatible contexts");
        }
        ContextComparison::Invalid => {
            ui.colored_label(egui::Color32::RED, "✗ Invalid or mixed references");
        }
    }
    
    // ID overlap
    if let Some(overlap) = &report.id_overlap {
        ui.label(format!(
            "Overlap: {} of {} foreground genes in background",
            overlap.foreground_in_background,
            overlap.foreground_total
        ));
    }
    
    // Diagnostics
    ui.collapsing("Diagnostics", |ui| {
        for warning in &report.warnings {
            ui.label(warning);
        }
    });
}
```

## Testing Plan

### Unit Tests
1. Test background inspection operation execution
2. Test context comparison logic
3. Test ID overlap calculation
4. Test error handling

### Integration Tests
1. Test full workflow: resolve → check background → compare groups
2. Test with various resolution sources (catalog, explicit, GO)
3. Test with incompatible contexts
4. Test with missing resolutions

### UI Tests
1. Test form input validation
2. Test worker thread lifecycle
3. Test report rendering
4. Test error display

## Success Criteria

✅ G1 background inspection UI implemented  
✅ G2 group comparison integrated into main workflow  
✅ State management working correctly  
✅ Worker threads properly isolated  
✅ Error handling in place  
✅ Documentation and tooltips added  
✅ Unit tests passing  
✅ Integration tests passing  
✅ No regressions in existing gene set features  

## Risks and Mitigations

### Risk 1: Worker Thread Conflicts
**Mitigation**: Use existing `group_worker()` pattern from `gene_set_groups_ui.rs`

### Risk 2: State Management Complexity
**Mitigation**: Follow existing `GroupView` pattern with project binding

### Risk 3: Performance with Large Gene Sets
**Mitigation**: Use background workers, show progress indicators

### Risk 4: User Confusion (G1 vs G2)
**Mitigation**: Add clear tooltips and workflow documentation

## Related Files

- `src/app/gene_set_ui.rs` (6776 lines) - Main inspector
- `src/app/gene_set_groups_ui.rs` (960 lines) - Group comparison
- `src/app/gene_set_heatmap_ui.rs` (540 lines) - Heatmap view
- `src/engine/analysis/gene_set_background.rs` - G1 engine
- `src/engine/analysis/gene_set_groups.rs` - G2 engine
- `docs/cli/gene-sets.md` - CLI documentation
- `docs/protocol.md` - Operation specifications

## Time Estimate

| Phase | Task | Duration |
|-------|------|----------|
| 1 | G1 Background Inspection UI | 2-3 hours |
| 2 | G2 Integration | 1-2 hours |
| 3 | Documentation | 1 hour |
| 4 | Testing | 1-2 hours |
| **Total** | | **5-8 hours** |

## Notes

- G1 and G2 are **complementary**, not alternatives
- G1 validates context compatibility before G2 analysis
- G2 can work without G1, but G1 helps catch errors early
- Both operations are read-only (no project mutation)
- Engine operations are already tested; focus on UI integration

## Next Steps After Completion

1. Update roadmap to mark G1/G2 integration complete
2. Add to CHANGELOG.md
3. Update GUI documentation
4. Consider G7 heatmap integration (if not already done)
5. Review with Glen for scientific validity

---

**Task owner**: Codex  
**Reviewer**: Glen (for scientific validity)  
**Target completion**: 2026-12-30