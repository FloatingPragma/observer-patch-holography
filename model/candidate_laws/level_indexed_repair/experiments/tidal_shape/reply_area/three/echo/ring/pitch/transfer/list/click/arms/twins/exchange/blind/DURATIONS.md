# Can the same local clock time a fifth observer?

**2a and 2b · Bounded Level 202, seed 1486.** Start from the
[phase switch](ADVANCE.md). A positive time per pair of consecutive
signed entries works on 19, 8, 23 and 40, with constant delays per
directed sponsor link in each history. Take that same table to **38**.
Every such table fails the [three-departure test](../../../../../../../../../../../../../../openRSI/relay_work/REPLIES.md)
if the delay from 23 to 38 repeats.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=fifth-observer) · [Reader and exact certificates](durations.py) · Run `python3 -IBS durations.py`.
Neither a common origin nor a preassigned period is used.

## What the phase switch tests

Use setting D, comparing the two initial placements. Count the selected
intake as n. Match each dispatch of 40 to its receipt at 23. In reversed
priority these intervals at 23 include both endpoints.

| Placement | n to n+1 | n+1 to n+2 |
|---|---|---|
| 21 | 3452013 | 323 |
| 38 | 35203 | 34123 |

The longer word in each column is the shorter with entries inserted.
Which placement has the longer word switches. Yet **every signed entry
and every registered report at 40 through dispatch n+2 agree**. The
same test works on the reflected arm. For ordinary priority use n−1
to n for the first interval. The checker verifies all 40 pairs.

Suppose inserting these entries strictly increases elapsed time under
a repeatable local reading. Then the first duration divided by the
second is larger in the first placement. Any positive fixed cost per
event code predicts this. If the sponsor predicts a repeatable ratio
from its identical prefixes, fixed delivery time within each placement
instead requires identical ratios. Clock gains cancel separately.
Charging by the **transition** between entries can keep a duration fixed
when an inserted event splits a gap.

## A clock that fits both arms

Charge each transition once, using its row for the preceding entry and
its column for the next. Blanks are unused on the four observers. The
numbers are example units.

| From / to | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| 0 | | 7 | | 13 | 14 | 15 |
| 1 | | | 1 | 6 | 7 | 8 |
| 2 | 1 | | | 5 | 6 | 7 |
| 3 | 5 | 3 | 4 | | 1 | 2 |
| 4 | 4 | 2 | 3 | | | 1 |
| 5 | 3 | 1 | 2 | | | |

All direct contacts fit on every one of the 160 phase histories and
168 [six-order histories](../../../../../../../../../../../../../../openRSI/relay_work/SPANS.md). The sum of both
directed delays is 1 for 19 and 8, and 9 plus the number of payers before
40 in 23's booking priority for 40 and 23. Each positive sum can be
split freely by translating its sponsor's origin. The reader checks
all indirect paths between 8 and 23. Their strict bounds leave a
nonempty interval of relative origins in each history. The remaining
entries can be inserted in order. The other four clocks and the other
link delays are free in this construction.

In the second D placement the matched exchange at 40 reads 203 on
both priorities. Its inner wait at 23 is 520 ordinarily and 3520 under
reversal. Under that common reading the difference of the two delay
sums is precisely the price of 35. The digits name local slots. Changing
priority changes which payer fills each slot. As a control, allow 40 to
date its own receipts earlier by the priority index above. All issue
intervals and all receipt intervals separately stay fixed. All four
books still admit strictly increasing dates, but the second delay sum
now stays at 9. An independent receipt-to-issue comparison would matter.

## Why all such tables fail at 38

Let T be the cost of 0120, the sum of three positive transition costs.
For every two successive payments in one direction on either direct arm,
repeatable delivery equates the cost of the signed departure interval
to that of the arrival interval. Use **only** these within-history
equations from the 160 phase trials. Their 130 distinct pairs of words
give rank 18 in 36 possible costs. The reader uses rational elimination
to check each following equality by reducing its coefficient vector to
zero against those rows.

| Reader | Signed entries in the six-order histories | First gap | Second gap |
|---|---|---:|---:|
| 23 departs | 12, 19, 24 | 3T | 3T |
| 38 receives those payments | 2, 6, 8 | 2T | T |

The ratios 1 and 2 disagree even allowing an unknown constant gain at
38. This transfers the table between preparations, without carrying
any fitted link times across them. **In 152 of the 168 histories the
same implication already follows using only that one history's direct
contacts.** The single-history check is inconclusive on the other 16.

A changing delivery delay could include booking. A clock using more
context or a different local calibration at 38 could also fit. This
test determines neither a propagation time nor a gravitational field.
