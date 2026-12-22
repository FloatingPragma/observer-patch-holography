# Do the tracks favour continued forward motion?

**A track can persist for tens of transfers. The next contact
shows no extra preference for a forward step.** Of 40,075 moves
following an arrival, 34,575 point forward in the proposed
chart. But the next two appointments after arrival both offer
a step forward. Only the third offers a reversal. Across all
79,697 eligible decisions, the fraction that moved forward or
held against a reverse offer was 50.06%.

[Plan and follow-ups](PLAN.md) · [Reader](read.py) ·
[Counts and scores](read.json) · [Independent tests](test_read.py)

## 1 · Track continuity

Use all four [pinned Spindle L3 deliveries](../../seal_survey/REPLAY.md).
These are complete unpulsed settlements from random starts.
Homes 0 and 1279 independently recover the public transactions.
Count a movement once, at the receiving home. A single becomes
a vacancy or double on an exchange with a vacancy or double
respectively. The new holder follows the same discrepancy through
contacts with singles, including holds. At a meeting with any
other discrepancy, even one of the same kind, the identification
ends. The remaining active history can also end first.

| Subsequent moves required | Starting arrivals with continuous identity | Of these, no reversal |
|---:|---:|---:|
| 0 | 43,264 | 43,264 |
| 1 | 40,075 | 34,575 |
| 2 | 37,556 | 27,874 |
| 5 | 32,226 | 15,081 |
| 10 | 26,479 | 5,600 |
| 20 | 19,477 | 912 |
| 50 | 9,493 | 20 |

The denominator stays 43,264. Starts overlap. Among the
3,189 arrivals without a subsequent identified move, 3,122
met another discrepancy and 67 were still pending at consent.
Persistence in this table concerns a locally traceable signed
load. A curved route can turn many times without stepping back
onto the immediately preceding home.

## 2a · Predict before opening the next comparison

For each arrival keep **every** subsequent offer against a
single up to and including the next move. Use the incoming loads,
the previous transfer and the local order. Withhold the current
opening difference, the decision and all later answers. There is
no condition on another move, success of a return, or duration.
Only the holder, never both endpoints, contributes the forecast.
The [selection issue](../../free_signal/README.md) matters even
for one intervening hold.

Use normalized face centres of the [supplied round chart](../../../../archived_laws/unison/round_screen/geometry.py).
Call an offer forward if the chord of the previous move has
positive dot product with the proposed chord. On the observations
that coincides exactly with offering a partner different from
the previous home. Of 41,357 offers immediately after arrival
all point forward and 20,785 are taken. The first offer alone
cannot compare forward and reverse. Including holds gives
34,575 moves on 68,876 forward offers and 5,500 moves on
10,821 reverse offers.

Under the [unchanged comparison law](../../../unison_loom/law.py),
the common electric mean cancels. The two independent Gaussian
opening errors have a fair difference sign. Each odd contact uses
its own sign once. The [integer split](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/sphere.py)
then moves the discrepancy with probability one half, irrespective
of charge and entering direction. This statement uses ideal
continuous draws. The implementation aborts on a tie. When the
signs are revealed, the allocation rule recovers all 79,697
answers. That is a control of the decoding.

Let a success be moving on a forward offer or holding on a
reverse offer. Compare the forecast 0.5 with a supplied 0.55
chance of success at every eligible contact. The log score
advantage in natural units is the sum of −log(1.1) for successes
and −log(0.9) otherwise. The [report](read.json) includes the
opposite tendency, each charge separately and the late records
from active label 65. The separate forward and reverse columns
in that file score the probability of **moving** in that subset.

| History | Successes | Offers | Rate | Bounds on mean conditional success | Log advantage over 0.55 |
|---|---:|---:|---:|---:|---:|
| L3-1804 | 12,971 | 25,877 | 0.5013 | 0.4857–0.5168 | 123.51 |
| L3-2804 | 6,678 | 13,394 | 0.4986 | 0.4769–0.5203 | 71.12 |
| L3-3804 | 10,272 | 20,399 | 0.5036 | 0.4860–0.5211 | 87.96 |
| L3-41004 | 9,975 | 20,027 | 0.4981 | 0.4804–0.5158 | 108.36 |
| External pool | 39,896 | 79,697 | 0.5006 | 0.4916–0.5096 | 390.96 |

Here and below the pool is a comparison across preparations.
The checks are exploratory on previously inspected settlements.
The individual histories already distinguish the two forecasts.

## How much continuation does the appointment order predict?

For an uninterrupted sequence of offers the possible directions
repeat forward, forward, reverse. On fair decisions the chance
of reversal on the next move is the sum of 1/8, 1/64 and so on,
or **1/7**. An interruption can itself depend on prior decisions.
Conditioning on seeing the next move can change those odds.

To handle interruptions, start each arrival with one unit of
credit. A hold takes the credit to 2, then 4, then back to 1.
A move pays 0 for forward or 7 for reverse, closing this forecast.
Keep the current credit at a collision or stop. Each next
change has mean zero because the possibilities are ±1, ±2
and ±3 respectively. Across these settlements there are 5,500
reversals, 4,785 units retained at collisions and 116 at consent.
The difference from the starting credit is
7 × 5,500 + 4,785 + 116 − 43,264 = 137. The sequential bound
below is 2,478 units. This follow-up checks a consequence
of the same contacts, without assigning a clock time to a slot.

## Why the bounds allow a changing number of offers

Read contacts in any legal order that respects each home's slots.
Reveal each fresh contrast only after its forecast. In this
order eligibility is decided by earlier allocations, including
whether a new active write opens. Under the ideal draw model
the current difference sign is still fair. This order is for
analysis. The instrument can draw all opening errors together.

For any binary forecast target subtract its conditional mean.
After $n$ eligible decisions write $S$ for the sum of these
differences and $V=n/4$. The conditional log moment generating
function of one centred answer at $t$ has value and slope zero
at zero. Its second derivative is the variance of a tilted
binary variable, at most $1/4$. Hence
$\exp(tS-t^2V/2)$ has conditional expected multiplier at most
one. For the credit check use $V$ equal to the sum of squared
possible changes instead. The same argument applies on each
symmetric interval. At ineligible contacts neither sum changes.

Mix over a centred Gaussian $t$ with precision $b=250$ for
binary answers or $b=1000$ for credit. Completing the square
gives $\exp(S^2/(2(V+b)))/\sqrt{1+V/b}$. Its expectation at
a threshold crossing stopped at any finite horizon is at most
one by iterated conditioning. Thus crossing $1/\alpha$ at any
time has probability at most $\alpha$. Invert this inequality
for the average of the conditional means along the realized
offers. We use $\alpha=0.01/(5\times64)$ for four histories and
a pool, allowing up to 64 comparisons each by a union bound.
The pool assumes distinct independent random starts and fresh
draws. These allowances apply to this specified family only.

## 2b · The vacancy returning to 494

On [the selected tour](../PLAN.md), from launch at home 494 on
write 199 through return on write 201, all eleven intermediate
holders moved the vacancy on their very first following offer.
The [report](read.json) lists home, active label, local slot,
partner, forward flag and motion flag for each. The route was
selected after observing its speed. Scoring that streak as a
fresh sample would favour a persistence claim by construction.

These timings use local active writes, with the [reference](../../CLOCK.md)
increment $\pi/(6\log 3)$ per write and no measured subslot
duration. Neither the chart nor the signed load supplies a
physical momentum. The result constrains one proposed directional
effect in individual transfer records. Establishing inertial
mass would require a calibrated relation between an identified
excitation's response to an impulse and its free motion.
Collective motion and other observers' reconstructions remain
open.

## Repeat

Set L3 to the [archive directory](../../seal_survey/REPLAY.md)
and run from the repository root. The reader replaces its own
report. The tests use the included unchanged L3-1804 transaction
stream, check its release digest and independently follow the
holder at every local appointment. The other three full streams
and the analogue contrast check require the archive.

~~~sh
python -m model.candidate_laws.unison_spindle.three_station.kinetics.read "$L3"
python -m pytest -q model/candidate_laws/unison_spindle/three_station/kinetics
~~~
