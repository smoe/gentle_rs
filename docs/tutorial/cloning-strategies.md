# Cloning strategies in GENtle

These GENtle teaching diagrams use fixed examples, not current project data.

## Golden Gate — Select the single-insert routine

**Open the catalogue.** Choose Patterns > Routine Assistant. Enter “Golden Gate” and click Find Candidates. Select Golden Gate Type IIS Single Insert. The exact title matters: this routine covers one vector and one insert, not a series of inserts.

**Read the explanation.** Open Explanation. The routine describes a digest and a sticky-end ligation preview. In the drawing, V is the vector and 1 is the insert. Replacing the grey region creates two junctions because both ends of the insert meet the vector.

![Select the single-insert routine](figures/gate-one.svg)

## Golden Gate — Read the junction before preflight

**Connect the drawing to the routine.** In Explanation, locate the Type IIS requirement. The enzyme recognises the grey sites but cuts beside them. That separation lets the recognition sites leave while the coloured bases remain. The primer can supply those bases before cutting.

**Review the inputs.** Choose Continue to Parameters. Identify the vector and insert records before preflight. Their roles matter because the retained ends must pair at both boundaries. The letters below illustrate one boundary; they are not taken from your project.

![Read the junction before preflight](figures/gate-origin.svg)

## Gibson — Review both overlaps in GENtle

**Load the offline example.** Choose File > Open Tutorial Project > Gibson Specialist Starter Project (offline), then Patterns > Gibson. Select gibson_destination_pgex and gibson_insert_demo. Use the defined opening from tutorial 03.05: it determines which destination ends meet the insert.

**Preview and inspect.** Click Preview Gibson Plan. In Review, inspect both Resolved junctions. Each overlap is shared by the two neighbours, so the yellow X occurs only once in the joined product. Export Mechanism SVG saves the plan-specific diagram, unlike the teaching sketch below.

![Review both overlaps in GENtle](figures/gibson-one.svg)

Further steps: [Routine Assistant](../gui/routine-assistant.md) · [Gibson opening and review settings](03-05_gibson_specialist_testing_gui.md).
