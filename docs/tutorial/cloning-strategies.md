# Cloning strategies in GENtle

Native Linux GUI details (33d4001b) accompany fixed GENtle teaching diagrams. The diagrams are not generated from the displayed project.

## Golden Gate — Select the single-insert routine

Open Patterns > Routine Assistant. In query, enter Golden Gate and click Find Candidates. Scroll to Golden Gate Type IIS Single Insert and click Select. The first result in this session was Destination Cleanup, a different task.

![Selected single-insert routine](figures/native-expl.png)

Compare opens on Explanation. Check the primary routine name before continuing. One insert replaces the grey section of the vector, so it meets the backbone at two ends. The cartoon enlarges just one of these junctions.

![Select the single-insert routine](figures/gate-one.svg)

## Golden Gate — Identify the two DNA records

Click Continue to Parameters. The requirements appear above the input fields. The vector supplies the retained backbone (V); the insert supplies the new segment (1). The fields take project sequence IDs, not the cartoon labels.

![Sequence ID fields and requirements](figures/native-params.png)

The Type IIS enzyme recognises a site beside the cut. The grey regions can therefore leave while the coloured bases remain. The illustration explains the junction requirement; the empty form above is not a preflight result.

![Identify the two DNA records](figures/gate-origin.svg)

## Gibson — Read both sides of the insert

File > Open Tutorial Project > Cloning & Assembly > 03.04 Gibson Specialist Starter Project (offline) opens the 03.05 guide. Choose Patterns > Gibson… (not Gibson/). Select gibson_destination_pgex and gibson_insert_demo. Use the suggested SmaI opening, leave the design targets at their defaults and click Preview Gibson Plan.

![Preview status and warning](figures/native-review.png)

![Both junction members](figures/native-junction.png)

Review reports 2/2 junctions and one warning. The rows follow destination to insert, then insert back to destination. The warning concerns a priming segment with three matches, not a missing junction. The yellow X occurs once because the two neighbours share it.

![Read both sides of the insert](figures/gibson-one.svg)

Further steps: [Routine Assistant](../gui/routine-assistant.md) · [Gibson specialist with fixed targets rather than the defaults pictured here](03-05_gibson_specialist_testing_gui.md).
