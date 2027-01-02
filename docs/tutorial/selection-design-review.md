# Two paths to the same four source IDs

Native Linux observation, 2027-01-01. Captures use the existing 33d4001b GUI,
not the 05934634 build. The binding assignments were also read in the latter
source (src/app/desired_construct_ui.rs). The newer junction editor and saved
draft guards were NOT accepted by this exercise.

## Begin with selected records

Open a disposable copy of docs/tutorial/inputs/gibson-project.gentle.json.
On gibson_insert_demo use Selection formula, Apply Sel and Extract Sel.
Return to the parent for each region. Here the observed input and the resulting
project ID suffix were =11..51 → 12_51_region (A), =81..121 → 82_121_region
(B), =151..191 → 152_191_region (C). The ID suffix reports a different
left number from the expression. Check the actual span rather than copying
one coordinate convention into another. These arbitrary intervals exercise
the interface, not a biological design.

![One source, three project regions](figures/selection-graph.png)

Open Desired Construct Cartoon. The default roles are examples; extraction
does not automatically bind them. Use Project sequence on each row. Assign
the destination and A, B, C; move C above B. Row IDs from the default draft
remain even when display labels change. They do not annotate the source.

## Begin with the target

In a fresh draft arrange the four slots before selecting any project IDs.
Then bind the same records from the saved project. Compare the sequence IDs
rather than the alphabetic dropdown order. Both paths show V, A, C, B.
This checks the visible bindings only, not fingerprint equality or execution.

The two cropped views were pixel-identical; this is their shared result.

![Both paths](figures/selection-first.png)

## Inspect a candidate without choosing it

Keep C in **Semantic requirement** and type “library L only”. Use **Inspect
candidate…** to select the project region ending in `152_191_region`.
Open **Composition** to inspect that source. The draft still asks for a
member of L; the preview does not test membership, sample a library or
supply DNA to a plan. Reorder C and the candidate follows its component ID.

- **Clear candidate** leaves the requirement alone. Save in semantic mode
  to retain the requirement, not the candidate.
- For a definite choice, switch to **Project sequence** and explicitly
  select the record. The editor never promotes the preview automatically.
- Use **Unknown placeholder** when the identity is unspecified. A placeholder
  is not a request for random selection.

Closing the window, loading a target or changing the project's structural
revision clears the candidate. A free-text library name records intent only.

## Check the round trip

On C, enter “library L only” under **Semantic requirement**. Switch to
**Project sequence**, bind C, then choose **Unbind**. Switch back to
**Semantic requirement**. Expect “library L only”, not “fragment”. Repeat
without **Unbind**: the same text should return. Switching to **Project
sequence** again should leave the picker empty.

Repeat with **Unknown placeholder** and **Exact sequence**. The inactive
requirement appears below the selected mode. Switch back to **Semantic
requirement** to edit it. Only the active mode is saved and used for planning;
reloading the target discards inactive text. This does not keep a second copy
of an exact sequence or a previous project selection. A library label does not verify membership or define a sampling policy.

**Historical comparison (33d4001b):** the last row below shows the old
failure. Switching to **Project sequence** discarded the requirement, so
switching back used the feature kind, “fragment”. **Unbind** only cleared
the sequence ID.

![Older build: the last row shows fragment instead of library L only](figures/selection-roundtrip.png)
