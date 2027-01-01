# Extra travel or a shift at the receiver?

**2a and 2b · The [same four funded books](README.md).**
Two observers can test a proposed geometry with their own records.
At 7 and 33 choose the last receipt of each intake. If each
observer gives these marks a constant spacing, one signed sum of
six travel durations must be positive. The observers can choose
different rates. **No regularity at the sender is required.**

There is an alternative. Give every payment the same travel
duration and let 33 date a close slightly earlier when it received
only one payment. This fits every record too. The shift can be as
small as desired. The [transfer argument](TRANSFER.md) determines
a rate within a family of readings. Its bounded errors still allow
this shift.

## Three comparisons

Yⱼ is the close at 7 after the reply from 16 at operation 12+6j
in 7's book. Vⱼ is the [corresponding close at 33](README.md#what-16-and-33-can-compare).
Each observer issues three payments between successive selected
closes. Observer 7 also receives three. At 33 the intake sometimes
has only one receipt. For j = 8 and 60 that receipt comes from 16.

    j =  8     33.51 ← 16.56 < 16.57 → 7.60 < 7.61
    j = 60    33.341 ← 16.368 < 16.369 → 7.372 < 7.373

Dots separate observer and local operation. Each line starts at V
and ends at Y. On Late subtract one at 16 and 33. For j = 33
the arrival at 7 and the last receipt at 33 follow this order
along the intervening books, starting at Y and ending at V.

    7.211 ← 18.214 < 18.215 → 35.195 < 35.196 ← 52.178 < 52.179 → 33.190

Only the last operation decreases by one on Late. All arrows match
a sender, door and ordinal. A left arrow denotes an incoming payment.
The reader checks the three comparisons on both sources.

Give each matched contact a positive travel duration d(sender,payee)
in a proposed additive comparison of the observers' dates. For
j = 8 and 60 let Dⱼ be d(16,33) − d(16,7) on that line. Put

    P = d(52,33) − d(52,35) + d(18,35) − d(18,7).

Local order gives V₈ − Y₈ < D₈ and V₆₀ − Y₆₀ < D₆₀,
while V₃₃ − Y₃₃ > P. If both lists are equally spaced within
their respective books, their difference is affine in j.
Interpolating at 33 between 8 and 60 gives

    52 P < 27 D₈ + 25 D₆₀.

For stable durations per directed contact this requires

    d(16,33) − d(16,7) + d(18,7) − d(18,35) + d(52,35) − d(52,33) > 0.

Every observer's origin cancels. Equal travel fails this test.
It uses exact spacing at the closes, a stronger premise than
counting work up to bounded error. The sign alone gives no
positive lower bound on the size of the difference.

## Two reconstructions of the same records

Use twelve comparison units per three issues. The following dates
are reconstructed only to check compatibility. No observer has
access to a clock outside the books. Let d be the usual travel
duration and z a positive difference. Let Iⱼ be one when the
intake at 33 contains just the receipt from 16, zero otherwise.
This happens at j = 8, 14 and 60 on the tested window.

| Comparison | Extra travel | Shift at 33 |
|---|---:|---:|
| Travel on 16 ↔ 33, both directions | d + z | d |
| Every other flight | d | d |
| Close Uⱼ at 16 | 12j | 12j |
| Close Yⱼ at 7 | 12j + 4 + z/4 | 12j + 4 + z/4 |
| Close Vⱼ at 33 | 12j + 4 + z/2 | 12j + 4 + z/2 − z Iⱼ |

Both even allow equally spaced requests and replies. With j
starting at −1 impose 7's 74 issues to 16 at 12j − 4 and
16's 172 replies to 7 at 12j + 4 − d. The first 74 round trips
take eight units each. This is a supplied comparison from the
[earlier test](../JOINT.md). It fixes no observed unit of time.

**Verification.** Run `python3 -IBS flight.py`. The [reader](flight.py)
identifies identical operation lists on the two source preparations.
It solves each arm separately, checking 662 imposed dates and
260,165 issues through clearance on each. Give a receipt the issue
date plus its flight. Each adjacent pair in a book gives a lower
bound on the next issue date after eliminating the receipts.
In topological order take the largest incoming bound, requiring
strict separation and checking every imposed date. Then check all
inequalities again. Both columns pass with (d,z) = (2,2).

At (0,0) and (4,0) both columns pass with ties allowed. Mix the
two limiting date lists with the strict list, putting weight z/2
on the strict list, (d−z)/4 on (4,0) and (4−d−z)/4 on (0,0).
Linearity preserves the specified dates and positive weight on
the strict list preserves all strict orders. Thus both work for

    0 < d < 4,     0 < z ≤ min(d, 4−d).

Consequently any positive tolerance on the dates at 33 admits
uniform travel for any d in that range. The only upper limit here
comes from positive handling within the chosen eight-unit round trip.
The older, narrower limit priced **receipts** at 33 on a shorter
interval. These two tests use different calibration premises.

## What could tell them apart?

At 33 compare V7 to V8, then V8 to V9, on a separately calibrated
local phase. The first account gives 12 and 12. The second gives
12−z and 12+z. For the two strict examples that is **12 and 12
versus 10 and 14**. An instrument resolving the difference must
be independent of the very issue count being tested. A finite
resolution leaves sufficiently small shifts open. The present
receipts supply no such additional phase. Neither account
identifies a metric, an energy scale or a gravitational source.

[Give one unit to 54 earlier or later](prefix/README.md).
The two rules above fail a further requirement if 33 must
fix each receipt's date when it arrives.
