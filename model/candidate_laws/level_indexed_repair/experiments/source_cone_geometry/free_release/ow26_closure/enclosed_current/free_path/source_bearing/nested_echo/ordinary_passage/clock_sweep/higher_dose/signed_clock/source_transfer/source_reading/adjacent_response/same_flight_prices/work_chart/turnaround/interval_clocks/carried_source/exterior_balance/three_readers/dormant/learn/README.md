# The earliest distinguishing receipt at 31 for seven more buyers

**2a and 2b · Bounded Level 202 q97, seed 1477, retained source at 25.** For each of seven initial buyers the earliest possible distinguishing receipt at 31 is **108** on the unchanged paths. Two passive source labels let 31 identify all three outcomes on that receipt. The same two labels work for 14 on 162 and 46 on 93. They tell each reader what happened during the initial probe, even when a later purchase delivers the answer.

[First forecast](PLAN.md) · [Original books](books.json.gz) · [Label forecast](MARKS.md) · [Labelled books](marks.json.gz) · [Replay](check.py)

## Which histories?

Take all seven other retained initial buyers in the [earlier census](../README.md) with the same three outcomes as buyer 52. They are 16, 29, 33, 35, 48, 54 and 75. Keep the same balancing grant and parking. After the probe clears, a closing buyer makes up to twelve separate one-unit purchases, each released to settlement. Stop when all three designated receipts have occurred. A reader gets no boundary between the purchases.

| Extra payment before the probe | During the probe | Labels predicted at the three receipts |
|---|---|---|
| None | 14 reached 161 before 46 reached 92 | Both |
| 268 paid 219 | Only 14 reached its target | From 270 |
| 270 paid 221 | Neither target occurred | From 268 |

## The original forecast missed nine readings

On fresh copies use closing buyer 7 or 52. The [rule from initial buyer 52](../../survey/RELAY_PLAN.md) uses the latest receipt counts from 0 and 25. It predicts the earlier relay action on **117 of 126** readings. The three readers agree in each comparison. With closing buyer 52 and initial buyer 29, 48 or 75, all three readers receive (159,118) both in control and after 270 paid. Agreement survives this change of buyer, but the inferred outcome can be wrong.

## How two labels restore the distinction

After the extra payment or control, place bit one at 270 and bit two at 268, in **every** preparation. These are supplied source labels. The detector writes neither the earlier choice nor the outcome. Each relay already holds one unit. A later incoming unit allows an issue carrying its label. A label then follows ordinary payments and persists through unions. The earlier payment can send the next issue to an empty neighbour and prevent that label from reaching the readers.

We selected the relays after reconstructing carried counts in the first books. On the same purchases the labels give all 126 correct answers. Reserve **0, 25 and 33** as closing buyers. All **189 of 189** additional readings agree with the table. On closing buyer 25 after 270 paid, 31 and 46 read (159,119) while 14 reads (161,122). All three see only the label from 268. This shared answer allows different readings of the reported clocks.

## Why 31 cannot tell earlier on these paths

On every initial probe the first three new receipts at 31, credits 105 through 107, each have a following issue before the probe encounters any of 219, 221, 268 or 270. The [reader](check.py) pairs every directed issue with the corresponding receipt. The sole mobile surplus makes these pairs a chain. Up to that point the causal past of 31 is identical across the three preparations. No new message from either changed contact has arrived. The full earlier words and the latest counts carried from every reporter agree. Later closing payments cannot change this prefix. Thus even a different passive registration on the same paths cannot distinguish those preparations before 108. The labels attain the bound. A new operation that sends a message earlier would change the comparison.

This establishes an order of learning on named clocks. There is no implied duration for a transfer. The calls overlap across readers and count exact comparisons on this panel.

Run `python3 -IBS check.py` here. It reconstructs the labels, contact matches and delivered reports. With the native dependencies run `python3 -IBu acquire.py` to repeat both service orders and verify that removing the labels preserves all purchases, routes and clock reports, including the reserved trains.
