# When can the payment records predict a later answer at W?

**2a and 2b · Whole Level 0 opening 5007 · OW-03.** On bid 3, doubling the comparison from one donor size to two changes what W's earlier records imply. Choose 96 or 102 units per donor. W's later answer at receipt **89** changes even though every compact payment record in the causal past through W's receipt **87** agrees. At receipt **88** a comparison with worker 13 suffices. W's own entry at 88 still agrees.

[Free releases and pulses at 30 and 36](../whole/books.json.gz) · [Other pulse dates](books.json.gz) · [Reading the replies](README.md) · [Independent check](past.py)

## Which earlier facts are compared?

Clear the occupied opening. Give one unit to 25 and one to the bidder, clearing after each. Release n each at 0 and 1 together, for n either 96 or 102. In matched trials use the same [bid](../whole/README.md), intake priority and intervention date. Worker 35 is W. At the end of the intake containing W's receipt t, give three units to W. Use every t from 25 through 42. A company bit is one if a receipt shares an intake with another receipt. Wait for a closing issue. **Number all receipts from release**, including the ones before intervention.

Compare compact [signed contacts](../../../../../SPEC.md#observer-notebooks-and-agreement), including their slots, payloads and orders, beginning at release. Include every earlier local contact and, for each receipt, the corresponding sender's issue by directed payment ordinal. Apply both rules recursively. The setup books agree within each pair. At the intervention the entire signed past through receipt t agrees in both free and both treated arms. The trigger payment itself is the same and the three extra units follow it.

This restriction to payment records matters. **The initial grants differ.** Each donor can distinguish them immediately by its own admission record. Its balance at equal signed prefixes differs by six. If those readings are included the full prior information differs. Clock readings in physical units, other channels into the tester and the grant record at another station are outside this test.

## The first difference at W

| Bids | Last W receipt with identical signed past | First different company bit at W | Answer on 96, 102 | Matched pairs |
|---|---:|---:|---|---:|
| 3, 10, 23 | 87 | 89 | 1, 0 | 108 |
| 6 | 86 | 89 | 1, 0 | 36 |
| 7, 20 | 86 | 93 | 0, 1 | 72 |
| 14, 16, 19, 29, 30, 34 | 86 | 87 | 0, 1 | 216 |

In all 432 pairs the absolute position of the first changed company bit is independent of the pulse date. If it is K, the new receipt number counted from the pulse is K − t. For example with bid 3 and t equal to 31, the [58th new receipt](../../../../../openRSI/phase_marks/SPLIT.md#thirteen-readings-from-one-free-release) has company for 96 only. The earlier response to the second new receipt agrees across amounts. The pulse is held fixed in this comparison.

The last receipt with an identical past is a stronger test than matching W's book alone. With that last receipt numbered L, W has exactly 2L + 3 common entries for which the whole signed past can agree. Its own book matches for 2K + 1 entries under ordinary priority and 2K + 2 under reversed priority. The two limits can differ because matching payments can have different earlier sources.

**Why the test finds the exact endpoint.** Start at each worker with its longest identical prefix. On each directed edge count the issues and receipts included. If the receipts outnumber the issues, truncate the receiver just before the first unmatched receipt. No common collection closed under predecessors could include that entry or any later entry there. Repeat to stability. Each cut shortens a finite book. At stability every included receipt has its issue, so the result is the greatest collection of common prefixes closed under predecessors. An entry at W belongs to that collection exactly when its entire signed past agrees. This also works for the four arms at the trigger by starting with their common prefixes.

## One question for 13

On bid 3 use either priority. Follow W receipt 88 back to payment 44 from 22 to W. Its issue is entry 264 at 22. The immediately preceding entry there is the receipt of payment 59 from 13 to 22. Ask 13 whether the intake immediately before that issue had company.

| Units at each donor | Position of that issue at 13 | Receipts immediately before it | Company at W receipt 89 |
|---|---:|---:|---:|
| 96 | 350 | 1 | 1 |
| 102 | 351 | 2 | 0 |

Thus **complement the bit at 13** to predict W's next company answer. The bit itself requires only the signs of the last two entries before 13's issue. It works in all 72 treated runs. Receipt 88 is the earliest W contact whose signed past permits a prediction on these pairs. Every signed comparison through the preceding entry agrees, so any deterministic predictor using only those earlier facts fails in one arm. At receipt 88 one extra bit beyond W's book is necessary and sufficient. The matching path establishes causal precedence. It does not deliver the computed bit to W. A comparison of the books supplies it.

Run **python3 -IBS past.py** here. This is a retrospective check of the archived preparations. The comparison demonstrates sensitivity to the donor amount and identifies an earlier record predicting it. A physical clock, material excitation, independent source energy or gravitational response requires further measurements.
