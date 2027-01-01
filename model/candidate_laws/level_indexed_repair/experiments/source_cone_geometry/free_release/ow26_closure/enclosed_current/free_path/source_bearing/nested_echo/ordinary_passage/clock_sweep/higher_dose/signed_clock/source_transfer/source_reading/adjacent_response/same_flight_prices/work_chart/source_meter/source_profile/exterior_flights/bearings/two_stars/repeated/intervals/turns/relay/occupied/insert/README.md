# When does an extra tick show up in the reply?

**2a and 2b · Bounded Level 202, seed 1477, q97.** Observer 7 can
tell whether 16 received an extra payment before replying. Register
their receipt counts and the first reply reports **83 versus 82** at
the very same local credit 97 at 7. A prediction from a third
observer's book also says when the difference disappears. It passed
on 26 further comparisons. The [timing test](#how-much-time-did-that-tick-take)
still admits two different travel times.

## Move a receipt without changing the bill

Use the [occupied experiment](../README.md) on both short sources.
The [plan](PLAN.md) moves one payment from 33 to 16. All numbers below
are extra grants unless the text names a receipt.

* At 7's first receipt from 18, give 7 two units as before. Give 33
  two on Early and one on Late. It pays 52 on both. Only Early also
  pays 16. Observer 16 hears from 7 first by its intake priority.
* On Late give 16 one unit directly at the end of that intake.
  Both copies now have stock three at 16. Each pays 7 then 29.
* At 7's next receipt from 18 make the usual purchases of 48 each
  at 0, 7, 9, 16, 18, 29, 33 and 35. Give 33 its missing unit on
  Late. After the next intake from 7 give 16 its balancing unit
  directly on Early. Settle everything.

Each site gets the same total grants on the two copies. Only 16 and
33 change their payment sequences. Every station has the same final
counts per door. Even the 1,212 payment codes at 7 and all delivered
and retained marks there from the original readers 0 and 5 agree.

On separate copies register 16 and 7 instead, from the start of the
source preparation. This changes which credits the instrument carries.
The [native replay](acquire.py) exchanges the array positions of two
homes, preserving physical addresses, lanes, doors and priorities.
It checks all payment words and balances against the original
registration before the pilot and at settlement, in both sender
orders. No book here contains four registered clocks.

## What the first forecast missed

Each direct reply reports 16's credit. These are the readings at 7 on
both the (3,3,0) source and the routed replacement.

| Direct reply | Early | Late |
|---|---:|---:|
| First | 83 | 82 |
| Second | 86 | 85 |
| 113th | 412 | 411 |
| 114th | 414 | 414 |

We predicted agreement on the second reply. Late did deliver its
missing payment. But 33 could already afford a new payment on Early.
The marks differ by one for 113 direct replies and agree for the
remaining 96. Counting **all** receipts at 7, the carried maximum
differs at positions 3 through 328 inclusive. The changed source
(4,1,1) pays 29 and 33 first. There is no first direct return on
that intake. Its first three marks at 7 are 82 on both copies.

## Predict the duration of the difference in direct replies

After that miss we [reserved 13 budgets](RESERVE.md) on both short
preparations. Replace the 48 at 33 by k. Keep its balancing unit
on Late. To predict the number of unequal direct replies, use only
the **original Early payment word at 33**. After its opening issues
0 and 1, start with k. Add the receipts preceding each next triple
of issues. Subtract three if affordable. The index of the first
unaffordable triple gives the answer, starting with one.

| k | 0 | 1 | 2 | 3 | 5 | 7 | 13 | 19 | 31 | 38 | 39 | 46 | 47 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Unequal replies | 1 | 1 | 3 | 4 | 7 | 10 | 23 | 38 | 69 | 88 | 89 | 106 | 111 |
| First common mark | 85 | 85 | 91 | 94 | 103 | 112 | 151 | 196 | 289 | 345 | 348 | 395 | 408 |

For the mark itself read the next direct reply in the original Late
run. Both predictions held on all 26 pairs through the first common
mark. Every subsequent direct mark agreed. Immediate cancellation
predicts just two of the thirteen lengths correctly per source.

**Why the counting works.** Early has paid one more unit to 16.
After the balancing purchase Late has one more unit in stock at 33.
While both pay triples their doors are 201 and 120. Both pay the same
three destinations. While 16 can also pay in full, no difference
in outgoing counts propagates beyond these stations. Thus the observed
incoming stream at 33 up to its first shortage transfers from the
original run. When Early can pay only zero, one or two, Late pays
one more. Its additional payment to 16 clears the offset. The hands
and balances now agree. Settlement preserves that agreement. The
[reader](read.py) checks full service at 16 through this cut and
the credit in every direct reply. A different preparation where 16
runs short sooner needs a separate prediction.

## How much time did that tick take?

At the original budget, compare three round trips. Each row uses
the same two operations at 7 on both copies. At 16 the digits run
from receipt of the request through dispatch. Digit 5 is the receipt
from 33. The two direct balancing grants are listed separately.

| Operations at 7 | Early at 16 | Late at 16 | Extra direct grant between receipt and issue |
|---|---|---|---|
| 2 to 6 | 352 | 32 | Late |
| 8 to 12 | 34512 | 34512 | Early |
| 668 to 671 | 3412 | 34512 | Neither |

This gives a test of any proposed duration calibration. Use the
original registration. Suppose the two copies price each matched
round trip equally at 7 from its identical local history. At 16
let each completed operation have a fixed additive cost, with r
for a receipt on door 5 and g for a direct grant. Write Δ for Early
minus Late and D for travel on both legs in common units.

    ΔD(first) = g−r      ΔD(second) = −g      ΔD(114th) = r.

Thus the change in travel on the last comparison must cancel the
sum of the first two changes. In particular, unchanged travel is
incompatible with any strictly positive fixed price for receipt 5,
even allowing a separate price for the grant. A clock using changing
prices or reading 16's marks at 7 can escape this test.
[Two enclosures](../counts/README.md) independently exclude fixed
positive code prices through settlement on the original experiment.

**A control with unchanged travel.** Give each directed payment the
same positive flight time d. Use steady issue periods for the first
74 calls at 7 and 88 replies at 16. The [joint check](timing.py)
assigns each payment the same issue and receipt dates across copies
except on 33 to 16. It enforces strict local order everywhere.
The extra receipt at 16 fits inside the same interval. Individual
operations can occupy different fractions of that interval.

The whole [equal-flight region](../flight/README.md#the-full-range)
survives this intervention. The same 73 enclosures and last launch
give its necessary inequalities. Identify issues by sender, receiver
and ordinal, eliminate receipts by adding d, and merge both sets of
local orders. On each short source the resulting 37,678 issues admit
all five boundary assignments with ties and the strict interior
controls. The same convex interpolation proves sufficiency.

In particular, with both periods 12 and round trip 8 the handling
can cost 4 with flights of 2 each or 2 with flights of 3 each.
The difference of a receipt tick is detectable in either case.
Distinguishing them still needs a duration reading independent of
these counts, or a proved restriction on how the costs can vary.
No duration in seconds or gravitational delay follows yet.

## Replay

Run `python3 -IBS read.py` for the [initial records](books.json.gz)
and [reserved comparisons](sweep.json.gz). It independently clears
224,678 and 1,756,336 working deliveries respectively, counting each
physical release once. Run `python3 -IBS timing.py` for the paired
duration test. In the native environment run `python3 -IB acquire.py`
and `python3 -IB sweep.py` to rebuild the baseline and the reserved
registration, including both sender orders. The latter archive keeps
the complete direct replies, losses and digests of the payment books
and marks at 7.

[The inverse measurement](RATES.md) uses 7's replies to reconstruct
33's receipt counts and bound the relative rate on those same records.
