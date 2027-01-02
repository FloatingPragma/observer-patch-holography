# When equal endpoint spans hide a change in delivery time

**2a and 2b · Bounded Level 202, seed 1486.** On the [two sponsors' clocks](LIMIT.md) the first and last reports are 79 turns apart in both directions. Look at two reports in between. In **every one of 256 histories**, at least one direction requires at least one receiver turn of variation in total delivery time, if each clock runs at a constant rate with fixed positions for issues and receipts within a turn. The rates can differ. The clocks need no common zero.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=middle-notice) · [Exact comparison](middle.py) · [Signed payment books](limit.json.gz) · [Preparation and acquisition](limit.py)

## What 40 can check with 19

Use the [two switches](SWITCH.md#a-trial-with-no-change-of-starting-doors) with the first unit given to 3. Use the longer trial with relay pulses at receipts 195, 237 and 315. Each sponsor counts one turn per three issues. After matching payments, 40 finds the first receipt whose causal past includes at least the indicated number of 19's receipts. The report is reconstructed from the books. The payment need carry no numerical message.

| Threshold at 19 | Turn reaching it | Turn of possible dispatch from 19 for the exact report | First receipt at 40 | Turn at 40 | Count reported |
|---:|---:|---:|---:|---:|---:|
| 70 | 138 | 139 | 72 | 141 | 70 |
| 79 | 156 | 159 | 82 | 160 | 80 |
| 102 | 202 | 203 | 104 | 204 | 102 |
| 110 | 217 | 218 | 112 | 220 | 110 |

Compare 70, 102 and 110. Both spans are 79, so constant delivery would require equal rates in these units. The middle dispatch comes 64 turns after the first, but the middle arrival comes only 63 turns later. In the reverse direction dispatches on 40's turns 140, 204 and 219 fit the three notices on 19's turns 142, 206 and 221. One direction can pass this test while the other fails.

## Allow every possible dispatch

Only the third issue of a sponsor turn goes to a working neighbour. The other two go to the collector. All sponsor receipts come between complete triples. If the sender reaches count n on turn t(n), the first issue that could convey it is on turn t(n) + 1. For the exact count m observed, require t(m) + 1 instead. The latest possible turn is the last working issue from that sender in the receiving record's signed past. The reader propagates issue numbers through matched payments in order and verifies the reported count on every receipt. We allow every integer turn in each interval independently, even if some combinations cannot fit the rest of the history.

Let the gaps between three chosen dispatches be a and b, and the gaps between first notices be c and d. Subtract the sender's dates times any positive relative rate from the receiver's dates. The middle difference lies

    |c b − d a| / (a + b)

receiver turns away from the straight line joining the outer differences at that sender date. Thus the range of the three delays is at least this large. Rate (c + d)/(a + b) makes the outer differences equal and attains the bound for this triple alone. Origins cancel. Take the smallest bound over the allowed issues.

## Which reports matter?

We checked 102 from the earlier comparison, then searched the other middle thresholds retrospectively. Each trial supplies two directions. These are counts of positive lower bounds among 512 comparisons, with outer thresholds 70 and 110.

| Middle threshold | Keep exact reported counts | Keep only threshold crossings |
|---:|---:|---:|
| 102 | 128 | 56 |
| 79 | 256 | 200 |
| 104 | 224 | 56 |

The 200 and 56 directions for **79 and 102** in the last column are disjoint. Together they cover one direction in every trial, towards the [phase reader](SWITCH.md) when the worker's gap is three and away when it is one. Even without the exact counts each of those directions needs at least one turn of variation. With exact counts, 96 directions need at least two turns at 104. Across all thresholds 71–109 with three distinct notices, 352 directions give a positive bound somewhere. Tests at 79 and 104 already cover them all. A zero bound leaves that triple undecided.

Using the count actually carried at the first crossing, the receiver's receipt number minus that count stays constant in exactly one direction per trial over thresholds 70 through 110. The [recount](phase_clock.py) allows overshoots. Thus a receipt-count comparison can pass in one direction while fixed turn clocks fail. The duration includes forwarding and waiting from sponsor dispatch to first notice. Fixed flight times with varying queues remain possible. So do changing clock rates or changing positions of receipts within a turn. This comparison does not identify proper time, distance or a propagation speed.

Run `python3 -IBS middle.py` here. The test reads the same histories as `python3 -IBS limit.py`.
