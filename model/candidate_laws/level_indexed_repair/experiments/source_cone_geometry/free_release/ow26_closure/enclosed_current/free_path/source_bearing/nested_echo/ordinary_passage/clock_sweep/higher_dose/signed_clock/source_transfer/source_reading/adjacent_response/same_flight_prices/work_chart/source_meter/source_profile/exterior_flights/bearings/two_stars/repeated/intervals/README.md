# Two clocks meet at the source experiment

**2a and 2b · Bounded Level 202, seed 1477.** On the first free
signal from 7, observer 18 hears from 7 at credit 54 or from 35 at
credit 56, depending on the distribution of six source grants. The
reference signal reaches 18 at credit 58 in both cases. Can the
[two-frequency clocks][clocks] also time the observers who made
these measurements?

On a paid copy of each preparation, observers 16 and 7 can each
put one interval of the other strictly inside one of their own.
This tests clock shapes even if the two observers use different
time units. **All four previously tested grids fail this transfer.**
A fourteen-position clock fits the two local cycles and all six
earlier releases under the assumptions below.

## A comparison on the same preparation

Follow the [signed two-emitter experiment](../../README.md) through
the first release from 7. That grant is now clear. Keep the original
for the reference from 20. On a copy fund 0 and 18 with five units
each and 14, 16, 48, 52 and 54 with three each. Keep the existing
hands and priorities. Read each observer's operations from one at
the cut. The extra funding is a supplied instrument. The clock
comparison takes place after detection.

| Observer | First nine codes | Start | Middle | End |
|---|---|---|---|---|
| 16 | 012345012 | issues at 3 | receives at 4 | issues at 9 |
| 7 | 345012345 | receives at 2 | issues at 5 | receives at 8 |

All three [predictions](PLAN.md) held on both source profiles and
the routed replacement. Moving one grant from 16 to 0 changed the
starts to 013 and 350 respectively and broke the comparison in
each case. Both sender orders gave the same records.

## What the two observers agree on

The first, second and third payments in the table respectively link
16's start to 7's start, 7's middle to 16's middle and 16's end to
7's end. Arrows mean actual transfers.

    16.3 → 7.2 < 7.5 → 16.4 < 16.9 → 7.8

Call 16's two durations A and B and 7's C and D. Every common
additive dating with positive delays gives A > C and D > B.
Multiplying and cancelling units gives

    A/(A+B) + D/(C+D) > 1.

Each fraction uses only one observer. No synchronization, fixed
travel speed, equal rates or repeated cycles are needed for this
inequality. It constrains possible readings of the clocks. It does
not measure the individual fractions.

Test the repeating phases 0,u,v,r,s,t for codes 0 through 5
with successive gaps a,b,c,k,b,f and total T. The repeated b is
from the two original reciprocal contacts. In the new comparison
the first fraction is c/T and the second is (b+c+k)/T. Their sum
must exceed one, or equivalently **c > a+b+f**. This transfer uses
the same proportions, with a free scale at each observer.

| Successive gaps | Sum of the two fractions |
|---|---:|
| 1,1,2,1,1,2 | 6/8 |
| 1,1,3,1,1,2 | 8/9 |
| 2,1,2,1,1,2 | 6/9 |
| 1,2,2,1,2,2 | 7/10 |
| 1,2,6,1,2,2 | 15/14 |

## How much of the earlier calibration transfers?

Keep [exact equal delivery on the six original releases][equal].
There b > a and k < f < c+k. Hence a positive integer grid now
needs at least 1,2,6,1,2,2 positions in its six gaps, respectively.
The last row attains this lower bound. In units with T = 28 the
phases are 0,2,6,18,20,24. On the original apparatus every one of
115,971 transfers can take five units. On the new one assign 16
origin zero and 7 origin −13. Each of the three measured payments
then takes **one** unit. The [reader](read.py) verifies every
payment order on the new books with these local dates and arbitrary
positive delays elsewhere.

This change of delivery time matters. With a common period on the
new pair, the sum of the first two deliveries is c−a−b−f. Two
old direct flights would cost c+k−f. Thus **the old flight fraction
cannot serve as a minimum here**. The
comparison establishes no clock for an isolated free return.

If one also asks P to [explain the grant by one flight](../../../../../../../../../../../../../../../../../../../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/pause/FLIGHT.md#do-these-clocks-transfer-to-the-source-measurement),
both 59-position solutions fail the interval test. A 61-position
clock fits the 34 grant comparisons and these source books with
different delivery times. The recorded proportions still leave
every open subinterval of the old flight range possible.

Run `python3 -IBS read.py` to check the [records](books.json.gz)
and the original transfers. Run `python3 -IB acquire.py` with the
reference simulator to rebuild the source, verify the original
signals and settle the diagnostic copies under both sender orders.

[clocks]: ../../../../../../../../../../../../../../../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/TWO_RETURNS.md
[equal]: ../../../../../../../../../../../../../../../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/EQUAL.md

The [larger paid network](turns/README.md) adds a contact at 55 and
74 that excludes fourteen positions. Fifteen fit the combined test.
The single-grant exposures also give a conditional duration comparison
on 7's returns.
