# Design From a Desired Construct Cartoon

**03.12 | Offline | About 15 minutes | Parent DNA optional for the draft**
[Native GUI comparison: two entry points and what Unbind preserves](selection-design-review.md)


Use this walkthrough when the most honest starting point is not an existing
plasmid but a statement of what the final circular construct should contain.
The **Desired Construct Cartoon** is an intent editor: it turns drawn component
order and explicit requirements into a versioned constraint contract. It does
not invent missing DNA, assert that material exists or silently authorize an
experiment.

## The interface contract

| Layer | Question | Stored or computed object |
| --- | --- | --- |
| Desired target | What must the construct contain, in what order and orientation? | `gentle.desired_construct_target.v1` |
| Candidate plan | Which strategies are conceptual, conditional or currently executable? | `gentle.desired_construct_plan.v1` |
| Operation cartoon | How would one selected route transform bound inputs? | route-specific protocol/report projection |
| Verification target | Which observations would support or contradict the intended construct? | evidence-specific report |

A complete-looking circle is therefore not the end of the workflow. It is the
constraint surface against which possible workflows are compared.

## 1. Open a disposable project and the target editor

Open any disposable project, including an empty one, then use the command
palette to open **Desired Construct Cartoon**. Opening the window and editing a
draft must leave project bytes, dirty state, journal and undo history unchanged.

Give the target a stable ID and a descriptive name. The first implementation
supports a circular target. Do not select or fabricate a parent plasmid merely
to make the diagram look complete.

## 2. Add components by knowledge state

Add components in the intended circular order. Give every component a stable,
meaningful ID and choose the narrowest honest knowledge state:

- **Exact sequence**: the target really specifies these bases. The bases are
  target knowledge; they are not automatically a project sequence or physical
  sample.
- **Project sequence**: bind a sequence that already exists in this project.
- **Semantic requirement**: describe a role such as promoter, coding region,
  tag, origin or selectable marker without inventing its bases.
- **Unknown placeholder**: preserve an intentional gap that must be resolved
  later.

Set orientation explicitly. Reorder components until the cartoon matches the
desired target rather than the order of whatever source records happen to be
available.

In the preview, assigned functional and infrastructure regions with known
base-pair lengths are proportional to one another. A missing length remains
schematic. Only explicitly unassigned flanks are compressed into neutral dashed
line arcs; that display does not claim randomness or absence of function. A
slight terminal taper indicates reading direction, while an explicit TSS uses a
larger outside arrow. These are visual cues, not evidence that GENtle inferred a
transcription unit or biological function.

### Leave a choice open deliberately

- **Unknown placeholder** records an unresolved slot.
- **Semantic requirement → Leave library member open** records intent. Enter
  L and click **Append to requirement**. Review the resulting sentence alongside
  any earlier requirements before saving. Only the requirement text is saved,
  not the input box. **Inspect candidate…** can show one example without
  selecting it. GENtle neither draws a random member nor checks membership.
- **Project sequence** is a concrete choice. It replaces the active requirement;
  inactive text remains available in this draft only. To save the open choice
  instead, return to **Semantic requirement** before saving.

### Reference stress fixture: M13

The repository includes a checksum-bound `NC_003287.2` M13 reference fixture as
a stress test for proportional circular geometry. M13 cannot honestly be
flattened into a simple series of non-overlapping genes: several annotated CDS
features overlap. The outer track therefore partitions all 6,407 bases exactly once into four
disjoint modules:

- intergenic origin/packaging infrastructure;
- replication proteins II, X and V;
- coat/host-entry proteins VII, IX, VIII, III and VI;
- assembly/extrusion proteins I and IV.

A thin circle marks the DNA centreline. The ten annotated gene arrows sit on
that line at their exact parent-module offsets, leaving bare DNA visible where
no gene is annotated. Overlaps II/X, VII/IX and I/IV alone move to adjacent
radial lanes instead of being flattened or silently truncated. The four
aggregated modules remain proportional but use narrow outer bands. The exact coordinate
ranges, complete reference digests and grouping rationale are stored in
`test_files/fixtures/m13/NC_003287.2.module_model.json`. The result is a
reference-derived module-and-gene projection, not a complete regulatory or
feature map. It does not infer a promoter or TSS absent from the reference
annotation and does not assert that physical or infectious material exists.

### Cartoon checkpoint: desired target

Check the component IDs, order, orientation and knowledge states against your
written design question. The cartoon establishes the intended structure and
constraint boundary. It does **not** establish source availability, exact DNA
for semantic/unknown components, construct function or experimental success.

## 3. Separate fixed requirements from flexible choices

Open **Boundary constraints** and choose **Add constraint** for the pair
you mean, including the last component followed by the first. Tick **Require
overlap (bp)** to set a length, choose the authority and add a note. Leave
the box clear for a note without a length requirement.

If you put C between A and B, the A → B requirement stays on A → B.
A planner-flexible rule becomes inactive with a warning and can be saved.
A user-fixed rule blocks saving. Add separate notes or compatible requirements
to the same pair; two different required lengths conflict. Restore the order or
choose **Retire constraint** if that requirement no longer applies. Removing
a component removes only its own boundary rules and lists them in the status.

Mark user-fixed requirements as fixed. Leave only genuinely negotiable choices
planner-flexible. Add motif or feature constraints where they belong, and keep
assumptions and nonclaims visible.

Examples:

- “This coding region must remain in frame” is a fixed target constraint.
- “Use any compatible bacterial origin” can be planner-flexible only if that is
  scientifically acceptable for the intended use.
- “Unknown promoter” is not permission to choose one silently.

The validator should reject duplicate/blank identities and inconsistent
bindings. A warning or unresolved component is useful information, not a reason
to fill the gap heuristically.

## 4. Read planning readiness without overclaiming

For each unspecified overlap, the Gibson strategy reports its 20 bp
default. This is a planner assumption, not a requirement you set on the target.

Inspect the candidate strategies:

- **Conceptual** means the route is an idea but lacks required bindings or
  implementation support.
- **Conditional** means a route such as commercial synthesis could become a
  procurement handoff after its conditions are met; it is not an order or a
  completed construct.
- **Executable** means GENtle can compile the exact currently bound intent into
  a supported operation and that operation's own validator accepts the inputs.

In this slice, destination-first Gibson is the only route that may become
executable. It requires all relevant project-sequence bindings and opening
coordinates. The existing Gibson planner remains authoritative for overlap and
product validation.

## 5. Inspect exact DNA without importing it

If a component contains exact target DNA, you may explicitly copy those bases
into an inline dotplot or composition preview. The preview identifies the
sequence span by digest and keeps `seq_id` absent. It does not import a project
sequence, change target readiness or turn an `id_hint` into a semantic identity.

Use this to ask questions such as “does this exact component contain an
unexpected repeat?” without pretending the entire desired construct is known.

## 6. Save only the reviewed target contract

Choose **Save target contract** only after reviewing the exact fingerprint.
Saving is an explicit project mutation: it persists the versioned intent,
creates the normal journal/undo record and is protected against stale or double
save. Draft editing remains read-only.

Reopen or edit the saved target only through its stable identity. A label,
colour, screen position or sequence similarity must not substitute for that
identity.

## 7. Apply a route separately

**Apply executable Gibson plan** is a separate action. It remains disabled until
the exact saved target is complete, current and accepted by the Gibson
validator. Apply must recompile the saved fingerprint rather than trust a stale
cartoon.

After apply, continue through the corresponding operation cartoon, From/To
lineage and project records. The desired-target cartoon remains the design
constraint; the operation cartoon explains the selected transformation.
Neither is evidence that the bench work succeeded.

## 8. Define verification before the experiment

Use the desired target to state what later evidence must cover:

- junctions or intended edits that must be observed;
- regions for which missing coverage remains insufficient evidence;
- diagnostic digests that are planning aids rather than proof of sequence;
- sequencing-confirmation targets kept separate from biological-function
  measurements.

Continue with:

- [03.03 Gibson overlap preflight](./generated/chapters/03-03_gibson_two_fragment_overlap_preview.md)
  for a machine-checked planning example;
- [03.05 Gibson specialist](./03-05_gibson_specialist_testing_gui.md) for a
  destination-first native workflow;
- [03.11 Molecular Workflow navigation](./03-11_molecular_workflow_navigation.md)
  to follow a cartoon element to its stored operation and record;
- [10.02 Sequencing Confirmation](./10-02_sequencing_confirmation_gui.md) to
  compare observations with an expected construct without upgrading gaps or
  low-confidence calls.

## Completion check

You are done when you can answer all five questions independently:

1. What target structure and constraints did I author?
2. Which sequence/material inputs are exact, project-bound, semantic or unknown?
3. Why is each candidate route conceptual, conditional or executable?
4. Which explicit action would mutate project state or apply an operation?
5. Which future observations would verify which parts of the target, and which
   claims would still remain unsupported?
