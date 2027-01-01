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

## Break the round trip deliberately

Set a semantic requirement on C, such as “library L only”. Switch to Project
sequence, bind C, then choose Unbind. Return to Semantic requirement.

![Before binding, while bound, after unbinding, and after returning to semantic mode](figures/selection-roundtrip.png)

The semantic text does not return. Selecting Project sequence replaces the
knowledge variant; Unbind clears only the sequence ID. Switching back seeds
the requirement from the feature kind. The loss is at mode change, not at
Unbind. A library label is not enforced membership or a sampling policy.

First acceptance criterion for a future mixed draft: changing a proposed
source must preserve the original requirement. Keep explicitly variable
membership distinct from an unfinished choice. Do not silently restore a
binding or transfer approval across a source change.
