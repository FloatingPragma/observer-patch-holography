# Can the next payment follow the same route on different clock readings?

**2a and 2b · Yes.** At the [first target receipt](README.md),
keep the purchase total fixed. Move eight grants from four
neighbours to one of the two observers. Even the exact directed
issue totals of every outside home stay the same. The sender
order at a distant observer can change. After clearance, launch
one fresh payment from 20. Within a comparison every station
records exactly the same new payment words. The clock readings
at emission and arrival can still differ.

## A finite prediction, with no large purchase limit

Give 18 eight units directly ($x=1$) or give its neighbours
7, 35, 20, 2 the amounts 3, 3, 1, 1 ($x=0$). Separately give
9 eight directly ($y=1$) or use 1, 1, 3, 3 ($y=0$). Both
choices can be made on one copy. For one block at 18 the
extra issues are nine at 18 and three at 9. Per 24 counting
units this is exactly the first column of the [local correction](README.md#what-the-interior-purchases-must-add).
This comparison uses a simultaneous split. A linear combination
of separate finite purchases needs its own check.

At each tested cut 18 has two units and 9 has one. For counting
only, let 18 with eight added units pay nine times, then 9 pay
three times. Both hands and holdings are restored, and the four
outside homes have precisely the split grants. For eight at 9,
let 9 pay eight times. At least two payments go to 18, which
can now pay three times, returning one to 9 for its ninth issue.
Every block restores the two hands, so the argument repeats.

Why can this counting order predict the native counts? Take any
complete legal clearing. In another legal order consider the first
issue that would exceed some home's final total. It has already
made exactly that many issues. Every other home has paid it at
most as many times as in the complete clearing, by fixed door
order. Its holdings cannot exceed the settled holdings, so the
extra issue is impossible. Exchanging the orders proves equality.
This reasoning only uses eligibility one unit at a time. The
registered half-services have such a serialization. Only actual
native records are used for sender order and dates.

| Relative to both blocks split | 18 and 20 | 9 and 7 |
|---|---:|---:|
| Extra receipt ticks before the fresh launch | $x+3y$ | $3x+y$ |

For example, each extra turn of 18 pays both 9 and 7 once.
No other supplier changes its outward counts. Thus 7 can
predict how far 9's first receipt of the new payment moves on
9's clock from the all-split comparison. It needs its own extra
receipts and confirmation that the signal reached 9. Both
observers can compare after clearance. No common time is read
at the cut. The later pulse travels alone with the same restored
hands and holdings within each set. Its sender order is fixed.
This experiment has empty source masks. It makes no claim of
equality of earlier pages or delivered clock marks.

## What transferred

For the combined purchase at the first cut, 20 launches at its
credit $32+x+3y$. Observer 9 records the signal at $51+3x+y$.
Observer 18 stays at $75+x+3y$ and misses it. These dates hold
on both allocations and the routed replacement.

We then [reserved three more cuts](LATER.md) in the same
[unmodified train](../TRANSFER.md). Each cut has four choices
and three preparations. All four offsets hold on **36 runs**,
including nine all-split baselines. The new signal's signed
words repeat in every group. The table gives local credits
for the all-split baseline. Apply the two offsets above to the
other choices. A miss requires a comparison with the launcher.

| Fork at 18 | 9 at fork | 20 launches | 9 first sees the fresh payment |
|---:|---:|---:|---:|
| 58 | 34 | 33 | 52 |
| 64 | 39 | 38 | 57 |
| 65 | 40 | 39 | No receipt |

## What failed

* In the initial single-block comparison, 16's first two senders
  distinguish the choice at 18. At 11 the third sender is 22
  for the purchase at 9 and 24 for its split. At [twice the
  budget](SECOND.md) the exact predictions score 5/6 and 3/6.
  The third sender on the split becomes 2 in all three cases.
* With both choices together, 11 still reads its bit. On the
  second preparation 16 can read (7,33) for either mixed choice.
  Pooling the first two receipts of 16 with the first three of
  11 resolves all twelve initial cases. The [rule](orders.py)
  was chosen after reading them.
* At the three later cuts this frozen rule gets **3 right, 9
  wrong and 24 outside its alphabet**. Even the two full sender
  lists give only 25 distinct classes summed over the nine
  groups of four. A retrospective alternative using the first
  eight senders at 37 and four at 33 separates the four choices
  over all 48 records without opening labels. Transfer of that
  choice of observers is untested.

The clock offsets follow from a measured premise and a finite
counting argument. A proper duration, a gravitational redshift
and a light bearing remain open. Matching outside totals alone
discards accessible observations.

Run **python3 -IBS orders.py** for the [first](books.json.gz)
and [doubled and combined](second.json.gz) purchases, then
**python3 -IBS later.py** for the [later records](later.json.gz).
In the simulator environment run **python -IB acquire.py** and
**python -IB later_native.py** to reproduce both native orders.
