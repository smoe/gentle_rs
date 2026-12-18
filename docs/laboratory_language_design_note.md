# Laboratory Language, Evidence, And Provenance In GENtle

Status: **non-binding design note for discussion**. This document proposes
language and interaction principles. It does not define a protocol schema,
a migration, an executable workflow, or modern laboratory defaults.

## Source And Scope

The immediate language sample is Rona S. Scott and Jean-Michel H. Vos,
“Rapid and Systematic Transfer and Recovery of Large BACs/PACs into Mammalian
Cells by HAEC Retrofitting,” in *Nonviral Vectors for Gene Therapy: Methods and
Protocols*, pp. 159–173, Humana Press,
[doi:10.1385/1-59259-139-6:159](https://doi.org/10.1385/1-59259-139-6:159).
The chapter was reviewed from user-supplied photographs; no page image or
extended source text is reproduced here. Its publication date was not visible
on the supplied pages, so this note does not infer one from secondary catalog
metadata.

The chapter is historical evidence for how practitioners explain a complex
molecular workflow. It is not, by itself, evidence that its constructs,
reagents, thresholds, terminology, safety practices, or analytical methods are
current recommendations. Scientific defaults require contemporary domain
review.

The durable observation is linguistic: laboratory practitioners describe one
project simultaneously as intent, material, intervention, conditions,
selection, measurement, evidence, uncertainty, conclusion, and methodological
lineage. GENtle should connect those views without collapsing them.

## Design Principles

1. **Use natural laboratory grammar.** Prefer labels shaped as **verb + object
   + goal or context**, for example “Insert XhoI site into pBS246” rather than
   “construct modification.”
2. **Pair short laboratory language with precise meaning.** A familiar label
   such as “pop-in” may accompany “Cre–loxP intermolecular recombination”; the
   short label must not replace the mechanism identity.
3. **Keep intent, prediction, material, and evidence distinct.** A saved plan is
   not an executed operation, a predicted product is not a physical sample, and
   an operation record is not proof of success.
4. **Treat selection, screening, confirmation, and recovery as operations.**
   They are not annotations on the preceding transformation or transfection.
5. **Express claims in levels.** “Present,” “correctly oriented,” “structurally
   intact,” “extrachromosomal,” “maintained,” and “recoverable” require
   different evidence.
6. **Preserve population scope and unsuccessful outcomes.** A clone, a pooled
   culture, and a cell population are not interchangeable. No signal, altered
   recovery, unresolved identity, and outliers remain visible.
7. **Attach provenance to what it supports.** Mechanisms, protocol steps,
   semantic roles, and claims can each have their own sources. “Based on,”
   “adapted from,” and “validated by” are not synonyms.
8. **Give each visual projection one clear question.** A physical map answers
   *what is where?*; a workflow answers *what is done with what?*; a mechanism
   cartoon answers *how could it work?*; an assay view answers *what was
   observed?*

## Proposed Controlled Vocabulary

This vocabulary is a discussion aid, not a wire contract. User-facing aliases
may be translated; stable engine identities, if later introduced, should be
versioned separately.

### Intent And Role

| Preferred concept | Natural labels and aliases | Required boundary |
| --- | --- | --- |
| `design_intent` | design, engineer, retrofit | Describes a goal, not an executed edit. |
| `functional_role` | shuttle vector, selectable construct, reporter | A role supported by features and context, not a synonym for sequence record. |
| `transfer_intent` | transfer into cells, introduce into host | Does not claim uptake, persistence, or expression. |
| `recovery_intent` | recover, retrieve, rescue back into bacteria | Recovery is a new operation with its own inputs and outcomes. |
| `maintenance_intent` | maintain episomally, retain over passage | A desired behavior until supported by longitudinal evidence. |
| `verification_intent` | confirm orientation, check integrity, estimate copy number | Names the question an assay is meant to answer. |

“Rescue” is useful laboratory language but overloaded. GENtle should retain it
as a searchable alias while presenting the explicit object and destination,
for example **Recover episomal construct into bacteria**.

### Material And State

| Preferred concept | Example user-facing label | Must remain distinct from |
| --- | --- | --- |
| `sequence_record` | pHS2 sequence record | Physical tube, functional role, or verified clone. |
| `construct_design` | planned BAC/HAEC construct | Material claimed to exist. |
| `predicted_product` | predicted Cre–loxP product | Observed or isolated product. |
| `physical_material` | DNA preparation, transformed culture | Sequence-only or computed state. |
| `clone` | bacterial clone 7 | Pool, population, or design. |
| `pool` | selected colony pool | One homogeneous clone. |
| `cell_population` | early-passage selected cells | A single cell or single construct copy. |
| `recovered_material` | recovered bacterial clone | Necessarily unchanged source material. |
| `molecular_state` | circular, linear, supercoiled, integrated, extrachromosomal | Sequence identity alone. |

A material can carry multiple supported roles and states. GENtle should not
infer a role from a filename, colour, feature label, sequence equality, or the
most recently viewed diagram.

### Operations

Prefer concrete verbs in user-facing workflow nodes:

- **Digest** DNA with a named enzyme.
- **Inactivate** an enzyme under recorded conditions.
- **Extract**, **precipitate**, **isolate**, or **purify** material.
- **Repair/fill in ends**, **phosphorylate**, or **add a linker**.
- **Ligate** named fragments or ends.
- **Recombine** named sites with a declared mechanism.
- **Transform** a bacterial host or **transfect** a eukaryotic cell context.
- **Select** under explicit conditions.
- **Screen** candidates against a declared criterion.
- **Confirm** identity, orientation, junction, size, or state with an assay.
- **Passage**, **pool**, or **isolate** a population.
- **Recover** material into a named destination context.

Do not replace this vocabulary with one generic `modify`, `process`, or
`validate` operation. Conversely, these natural verbs should not force one
historical implementation: “confirm insert orientation” may be supported by
several current assays.

### Conditions And Dependencies

Conditions belong to the operation or observation they qualify:

- host or cell line;
- required trans-acting factor;
- enzyme, buffer, medium, selection agent, and concentration;
- temperature, duration, passage, and sampling time;
- topology or molecular state required at input;
- control, reference, or comparison material;
- instrument or method version when it affects interpretation.

A dependency such as a required host factor is not a feature of the construct.
A selection condition is not proof that the selected genotype is present.

### Assays, Observations, And Claims

| Lane | Examples | What it may establish |
| --- | --- | --- |
| `assay` | digest analysis, gel/PFGE, junction sequencing, Southern blot, FISH | The measurement procedure and its scope. |
| `expected_signal` | predicted fragment sizes, expected junction, expected signal distribution | A testable prediction, not an observation. |
| `observation` | observed band, sequence call, signal count distribution | Recorded result before biological conclusion. |
| `claim` | orientation supported, structure supported, copy number estimated | Interpretation supported to an explicit level. |
| `exception` | altered clone, no recoverable DNA, unresolved band | An outcome retained rather than coerced into pass/fail. |

Suggested claim levels include:

1. material recorded as present;
2. expected size supported;
3. expected junction or orientation supported;
4. overall structure supported within assay resolution;
5. location or molecular state supported;
6. persistence over a stated passage or interval supported;
7. copy number estimated for a declared population;
8. recovery demonstrated;
9. recovered material supported as unchanged within assay resolution.

These are composable claims, not a universal ladder. A later assay can support
one level while leaving another unknown. GENtle must not compress them into one
unqualified **Validated** badge.

Suggested recovery outcomes are:

- **Recovered — unchanged within assay resolution**
- **Recovered — altered**
- **No recoverable material detected**
- **Unresolved**

The first label deliberately states the measurement boundary. It is not a claim
of complete sequence identity unless sequence evidence supports that claim.

### Method And Literature Provenance

| Relationship | Meaning |
| --- | --- |
| `based_on` | The method or reasoning substantially follows the cited source. |
| `adapted_from` | A declared change was made to a cited method. |
| `supports_mechanism` | The source supports the named mechanistic interpretation. |
| `supports_role` | The source supports a construct or component role. |
| `validated_by` | A cited experiment supports a specific claim. |
| `acknowledges_contribution` | Credits a human contribution without treating it as experimental evidence. |

A project-level bibliography remains useful, but it does not replace these
specific bindings.

## Laboratory Grammar For Labels

A workflow label should normally answer three questions:

> **What action? Which object? Toward which goal or context?**

Examples:

- **Insert XhoI site into pBS246**
  *Planned linker ligation; orientation still unconfirmed.*
- **Recombine HAEC shuttle with BAC clone**
  *Cre–loxP pop-in; predicted hybrid construct.*
- **Select transformed bacteria for recombinant clones**
  *Selection narrows candidates; it does not confirm structure.*
- **Confirm insert orientation by restriction analysis**
  *Expected and observed fragments shown separately.*
- **Recover episomal construct into bacteria**
  *Recovered clones may be unchanged, altered, absent, or unresolved.*

Specialist tools may retain compact expert labels. Their inspector or expanded
view should expose the precise operation, inputs, conditions, and non-claims.

## Proposed Inspector Lanes

A selected workflow or project object should not produce one undifferentiated
property list. Use stable lanes that remain meaningful across cloning methods:

1. **Identity** — stable record ID, name, topology, length, checksum, version.
2. **Physical map** — features, orientation, ranges, and bound sequence records.
3. **Functional roles** — declared or supported roles and their dependencies.
4. **Intent** — why the operation or construct was planned.
5. **Material context** — vial/record, host, clone/pool/population, passage.
6. **Operation** — action, inputs, conditions, outputs, execution status.
7. **Prediction** — expected products and assay signals.
8. **Evidence** — assays, observations, controls, files, and source bindings.
9. **Claims** — supported, contradicted, or unresolved conclusions with scope.
10. **Provenance** — derivation, method sources, adaptations, and attribution.

Unavailable lanes should say why they are unavailable. They must not be filled
by matching labels, colours, sequence equality, spatial proximity, or a stale
preview.

## Reasoning And Navigation

Where the project has explicit bindings, GENtle may expose the chain:

**planned operation → predicted product → physical material → assay →
observation → supported claim**

Every arrow needs an identity and relationship type. Navigation is read-only:
it reveals the owning record and evidence but never executes a step, creates a
sample, selects a sequence-tool subject, or upgrades a claim.

The existing project graph, Molecular Workflow, and mechanism cartoon can
remain three semantic zoom levels. A future assay/evidence projection would be
a fourth explanation, not a replacement:

- **Project graph:** what exists, and where did it come from?
- **Molecular workflow:** what is done with what?
- **Mechanism cartoon:** how is the molecular change explained?
- **Assay/evidence view:** what was observed, and which claim does it support?

Selections should retain the same explicit identities across views. Biological
colour, selection outline, evidence status, and claim confidence remain
separate visual channels.

## Example Evidence Card

**Claim:** Recovered construct retains the expected large insert within PFGE
resolution.

- Subject: recovered bacterial clone 7
- Source material: selected human-cell population, passage recorded
- Assay: restriction digest followed by PFGE
- Reference: original bacterial clone
- Expected signal: declared fragment pattern
- Observation: bound lane and observed bands
- Scope: size-pattern support, not complete sequence identity
- Outcome: supported / contradicted / unresolved
- Provenance: assay record, source file checksum, operator/time, method source

This structure is intentionally compatible with historical assays and modern
alternatives. A current sequencing assay can support a stronger claim without
rewriting the earlier observation.

## Adoption Path

### Stage 0 — Review language only

- Review the vocabulary with wet-lab users and Codex.
- Compare it with current GENtle glossary terms and several contemporary
  cloning, cell-engineering, and analytical protocols.
- Identify translations and overloaded terms such as *rescue*, *validation*,
  *maintenance*, and *clone*.

No product behavior or persistent schema changes in this stage.

### Stage 1 — Improve presentation without new claims

- Use **verb + object + goal/context** for new workflow labels.
- Show a compact laboratory alias beside a precise mechanism description.
- Separate intent, conditions, expected result, and non-claims in inspectors.
- Add search aliases without changing stable operation IDs.

This stage must remain display-only and backward-compatible.

### Stage 2 — Propose portable claim/evidence records

Only after contemporary-domain review, specify versioned portable records for:

- subject and population scope;
- assay and controls;
- expected and observed signals;
- claim type, outcome, resolution, and uncertainty;
- source/material/method provenance;
- missing, altered, no-result, and unresolved outcomes.

This requires its own protocol design and migration review. It is not authorized
by this note.

### Stage 3 — Bind additional projections

Later work may connect assay outputs to project, workflow, and mechanism
identities. Direct navigation should follow explicit stored bindings, preserve
ambiguity, and remain read-only. New cartoon types, workflow execution, sample
creation, scheduling, and laboratory automation are separate projects.

## Open Questions For Contemporary Review

1. Which terms feel natural across cloning, mammalian-cell engineering, and
   analytical laboratories today, and which are historical or field-specific?
2. Should **recover**, **retrieve**, and **rescue** share one search concept but
   retain separate preferred labels by destination and material type?
3. What minimum evidence is required before GENtle may display **identity
   supported**, **structure supported**, **extrachromosomal**, or **maintained**?
4. How should assay resolution be represented without implying a universal
   probability or confidence score?
5. How should clone, pool, population, passage, and timepoint identity compose
   with existing material and lineage records?
6. Which current formats can supply structured gel, PFGE, sequencing, imaging,
   copy-number, and FISH observations without turning attachments into claims?
7. Which provenance relationships belong in a first portable record, and which
   should remain human-readable annotations?
8. How should translations preserve natural laboratory language while stable
   internal identities remain language-neutral?
9. Which existing GENtle reports already contain claim/evidence structure that
   should be reused rather than generalized prematurely?
10. What is the smallest contemporary demonstrator that exercises this language
    without introducing a new execution engine or pretending historical methods
    are modern defaults?

## Non-Goals

This note does not:

- prescribe HAEC, BAC, PAC, EBV, Cre–loxP, FISH, PFGE, or any other method;
- define biosafety or clinical suitability;
- add a workflow executor, laboratory scheduler, editor, or automation route;
- define new cartoon templates or protocol migrations;
- infer physical evidence from a saved plan or computed preview;
- treat literature citation, acknowledgement, or file attachment as validation;
- authorize heuristic matching by labels, colour, sequence equality, layout, or
  recency;
- claim that one historical chapter represents all current laboratory language.

The intended outcome is narrower: give GENtle a vocabulary and interaction
frame that sounds natural to practitioners while keeping identity, intent,
material, action, observation, evidence, uncertainty, conclusion, and
provenance explicitly distinct.

The follow-up
[current-model audit](claim_evidence_current_model_audit.md) maps this language
to the existing project graph, molecular workflow, sequencing-confirmation,
gel-image and construct-reasoning records without proposing a schema change.
