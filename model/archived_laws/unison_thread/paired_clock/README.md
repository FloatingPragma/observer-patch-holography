# Two released clocks and one electrical source

**One preparation lets the observers distinguish two clock
intervals and predict a later arrival.** Changing the source
changes which transfer can reach 247 after release. During the
isolated trips, even removing the entire electrical step leaves
the two hands' predicted response unchanged. The time spent
in the legs is detectable on L3. The records permit different
divisions into travel and delay.

[The forecast available to 247 before the encounter](LOCAL.md)
· [Arrival and false positives](ARRIVAL.md) · [Plan](PLAN.md)
· [Forecasts](forecast/lock.json) · [Signs](signs.json)
· [Scores](results.json) · [Independent checks](audit.json)
· [Replay](REPLAY.md) · [Ordinary trips](../repeated_return/README.md)

## 1 · What ran

Use L2-1612001 and L3-1613001 on [Thread](../law.py).
In pp both caps gain. In pm the second loses. In the
[follow-up](BLANK_PLAN.md) both boundaries start single.
All six spheres run from the opening to consent. The Collider
service and reverse legal replay agree. Receivers 0, 3, 2 and
the last home agree within each sphere. The same draw streams
are used across arms. No comparison counts a delivery twice.

| Level | Homes | Paths | Trips per arm | Active writes | Seal at 0 | Seal at last |
|---|---:|---:|---:|---:|---:|---:|
| L2 | 320 | 23 | 184 | 72 | 96 | 94 |
| L3 | 1,280 | 159 | 1,272 | 70 | 118 | 114 |

These are **conditional preparations**. The experiment sets
opening loads, ballot priorities and orders within pairs of
actual fresh Gaussian offers. On a hop write it orders all
pairs touching the sending or taking home. This conditions
even pulses at single–single contacts. The counts per arm
are 1,555 such pairs out of 6,296 ordered on L2 and 10,754
out of 42,336 on L3. The procedure also holds the last vacancy
through 67. Every other offer and all later offers are free
in the six runs. The [additional arrival trials](ARRIVAL.md)
explicitly condition several later offers. The preparation
cannot estimate the prevalence of these paths in random starts.

## 2a · Which clocks do the signs test?

In the first trip A, M and B are 0, 3 and 2. A sends a double
to M at d = 2. M sends to B at r = 3. B returns it at s = 4.
M sends back to A at u = 5. Both endpoints record each transfer.
The [source comparison](source.json) includes all eight trips
on this path. Each active increment is $\pi/(6\log 3)$ in the
origin's reference clock calibration. These labels match events
in the protocol. They supply no clock for the universe as a whole.

* A resets on d. Its hand remains on a single until u. A takes
  the double and its displaced hand goes to M, where M reads it.
  This tests $u-d=w+2L$ turns.
* M resets on r. Its hand remains on a single until s and goes
  to B when B sends back the double. B reads it after $s-r=w$
  turns of M's clock.

We use all pairs of leg lengths $L=1,2$ and waits $w=1,3,5,8$.
These choices set the timing of the transfers. The sign is
a separate random measurement. The [reader](receipt.py)
reconstructs each interval from contact words, checks for
interruptions and verifies distinct end reports. The receiving
home has no extra free turn on that write. No assertion about
a stationary clock at B follows from reading a hand from M.

### What the signs resolve

The four original panels contain 2,912 trips and 5,824 signs.
The [two calculations](forecast.py) were frozen in `cc2daebce`
before the sign extraction for scoring. The table gives pp.
The pm signs match exactly with shared draws. Both panels give
the same intervals and rounded scores.

| Clock | Positive / answers | Predicted count | Retained rate, calibrated | Log advantage over stopped | Over 0.8 |
|---|---:|---:|---:|---:|---:|
| L2 A | 39 / 184 | 36.23 | 0.907–1.096 | 17.45 | 10.08 |
| L2 M | 44 / 184 | 40.17 | 0.807–1.125 | 17.76 | 2.04 |
| L3 A | 246 / 1,272 | 258.03 | 0.9455–1.028 | 189.49 | 29.27 |
| L3 M | 255 / 1,272 | 261.69 | 0.9405–1.064 | 172.22 | 34.16 |

The last two columns allow the rival one arbitrary relative
phase per clock role and panel. The decision threshold is
$\log 3200=8.071$. L2 M at 0.8 remains open. A phase per
answer would be a different test. The intervals use calibrated
phases and **one shared rate per role across routes**. The
resulting outer intervals for M divided by A are 0.7363–1.2404
on L2 and 0.9148–1.1254 on L3. They include equal rates.
These are pooled tests available to one receiver at seal.
Individual stations could have different rates.

For the A hand, give the rival a separate total turn duration
for each w, shared across both L and all paths. Allow any
duration from zero to $2(w+4)$, spread uniformly across its
actual pulse positions. The lower log advantages are **2.09
on L2 and 85.55 on L3**. L3 rejects that common-duration model.
A wait-dependent response at individual pulses is outside the
comparison. The test does not say which portion of a leg was
in flight.

[Scoring details and source test](METHOD.md) ·
[Rate and phase audit](audit.py) · [Independent controls](audit_blank.json)

## 2b · How much travel time is identified?

Here is a conditional inversion. Suppose a stationary comparison
assigns A time a per write. Convert each M write to b in A's
units. Let $2R$ be a common round-trip flight time and let
$h_L\ge0$ be the residual time outside the w interval, allowed
to vary with L but independent of w. The ideal clock labels give

$$
 a(w+2L)=bw+2R+h_L .
$$

Two distinct waits at L = 1 give $b=a$. The second leg setting
then requires $h_2-h_1=2a$. **Every $0\le R\le a$ works** by
taking $h_L=2La-2R$. Requiring distinct stations can exclude
zero while leaving arbitrarily small positive ranges. The
[Lean proof](Delay.lean) includes error bounds on the two
differences and a sufficient extra calibration. An independent
upper bound $h_1\le H$ gives $R\ge a-H/2$. The exact equations
are an interpretation of ideal labels. Finite sign measurements
leave the rate intervals above.

This identifies the missing comparison in the
[clocks and echoes proposition](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
(`prop:cap-echo`). A light return needs a separate measurement
of nonflight time. An [area inversion](../nested_volume/RIM.md)
also needs physical light labels, a calibrated volume measure
and a stationary clock on the same rim. A transferred hand is
insufficient to identify those objects. We have no calibrated
area response at fixed proper volume or common coupling to a
stress reading on these paths. Physical gravity, radial growth
and persistent particle identification remain open.
