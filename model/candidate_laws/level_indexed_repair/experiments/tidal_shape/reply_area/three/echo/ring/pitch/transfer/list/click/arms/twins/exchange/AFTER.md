# How long can a payment reveal the preparation?

**2a and 2b · Bounded Level 202, seed 1486.** In 26 of the [earlier comparisons](FRESH.md) there were two ways to prepare each outcome. One changed a first door and the other moved a unit. **After 24 quiet turns per sponsor, no sequence of grants chosen from the six outside histories can distinguish the two ways of preparing that same outcome.** This holds even if the observers read every arriving sponsor mark. An earlier intervention can tell them apart.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=grant-window) · [Native probes](after.json.gz) · [Finite proof and acquisition](after.py) · [Quiet records and later pulses](fresh.json.gz)

## A payment after four turns

Use doors 00100020 or 00100210 in order 19, 8, 21, 38, 23, 10, 3, 40. Occupy 19, 21, 23, 3 and 40 with one unit each. As before, 40 takes 600 units first and issues three times, then 19 takes its 600 units. Each counts one turn per three issues. Keep their registration. Neither 10 nor 3 shares its book.

Give 21 one unit after its first issue. Give 8 one unit after its first receipt from 21. These local events select the grants after four and five turns per sponsor. **On receipt three, 19 records turn six in both cases. The mark carried from 40 is 0 with the first opening and 2 with the second.** The six outside payment sequences still match in the recorded window. Both receipt priorities give this result.

Now wait for 8 to reach five receipts and pay it both units then. The mark from 40 on the next arrival from 3 at 8 is 0 versus 2. Another payment in that intake brings the larger value in both cases. Neither sponsor ever sees the difference in its retained history. This is the [distinction between an incoming mark and a retained maximum](blind/MARKS.md).

## What earlier probes can recover

For each of 26 classes, compare the two methods separately for each of the two outcomes. In 21 of these 52 comparisons the methods specify the very same opening. The remaining 31 compare different openings. This leaves 83 distinct preparations, or **166** including both receipt priorities. The following counts separate these preparations using only the direction and local door on each signed entry at 8 and 23.

| When probing may begin | Experiment on fresh copies | Distinct results |
|---|---|---:|
| At release | Give 8 three units on one copy and 23 four units on another | 166 |
| After the first sponsor visit | Same grants, each after that relay first receives | 152 |
| After five turns per sponsor | One unit at 8 when its receipt count reaches 93 | 104 |
| No probe | Quiet comparison | 52 |

For the first two rows compare each relay's first 11 entries on both copies. Ten entries give 164 results in the first row. For the last two rows use 210 entries on one copy. The same count of 104 follows with the pulse at 23 instead. The first sponsor, priority and preparation label are absent from these comparisons.

The first three counts are maxima for the **retained** readings under the following grant rules. The fourth reports a quiet comparison. Reading the arriving marks before merging raises the third maximum to **108**. Use the pulse comparison first. For two ambiguous results per priority use the two-unit test above on matched copies. Reconstruct the incoming mark from the individual transfers. It is absent from 8’s journal. On the second pair, with doors 00101020 and 00101210 and 23 initially empty, the mark is 0 versus 1. After the next sponsor visit even incoming marks leave the maximum at 104.

## Why later grants cannot do better

Use the eight workers, fixed contact order, empty labels and registration of 19 and 40. Keep the two workers on the prepared arm private. For each pair allow grants at all six other workers. Allow the amount and recipient to depend on their entire earlier records, including shared comparisons. Do not use a different registration, consult the two private books, change the service order or withdraw funds. Compare corresponding trials with the same external choices and sufficient memory.

The checker follows the actual payments, including both marks on each contact. It uses alternating service lanes to prove predictions on the observers' clocks. A lane visit is a step of the algorithm. It supplies no elapsed time.

1. **Quiet prefix.** Across corresponding preparations the outside histories agree. By lane visit 13 every worker has the same next door, balance and two sponsor marks in both trials. The sponsors' own receipt counts are included in those marks. The two private books can still differ.
2. **Continuation.** Those quantities and the next lane determine the next payments, their marks and every balance change. The edge ordinal on each outside contact follows from that observer's own book. With no labels or pages and no direct contact between the registered sponsors, the older private entries have no other way into an outside reading. Equal outside histories select equal next grants. Induction covers any finite continuation.
3. **The short interval before agreement.** For an earlier start, check every possible common grant choice through visit 13. A visit can issue at most three units. It suffices to enumerate the minimum grant for each attainable number of issues. More spending money left over can be admitted before a later visit. This covers every possible payment sequence. Grants themselves remain identical within a comparison. The sponsors are already funded for full visits.

In seven of the 31 different pairs, even granting immediately after the first sponsor visit gives identical outside readings and equal continuation data by visit three. This leaves at most $166-2\times7=152$ results. After ten visits, all 31 pairs give identical retained readings under every branch, leaving $166-2\times31=104$. Before merging the incoming marks, only two pairs per priority can still differ at that start. Starting after visit eleven removes those differences too. The experiments attain the bounds.

Run `python3 -IBS after.py` here. With simulator dependencies, `python3 -IB after.py --native` repeats 676 probe trials for 12 turns per sponsor in both service traversals and checks the archive. The menu and grant rules were selected by exploring schedules. These are counts of distinguishable cases across copies. They assign no probability to the openings. These bounds apply to the stated comparison and operations, with no inference of quantum probabilities.
