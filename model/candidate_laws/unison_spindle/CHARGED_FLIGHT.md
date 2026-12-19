# Can two frequencies weigh a returning charge?

**The Spindle signs distinguish a particular loss of clock
turns on charged exchanges. They leave different proper times
for the same trip.** Home 271 on L2-9093 can trace a vacancy
back after four flights. Even fixing the home rate, the
locations and the appointments, the two proposed schedules
below differ by 0.0185 home periods along that route. Their
probabilities for any event in all eight sign histories differ
by less than $3.6\times10^{-8}$.

The counterexample uses very fast clocks. A physical upper
bound on their rate would restrict it. A [comparison of arrival
order](#a-test-without-counting-turns) would distinguish these
two journeys without counting the hidden turns. It requires a
new experiment. The charge label here records a load difference.
These signs establish neither an electron nor a mass.

[Charged exchanges](charged_flight.py) · [Two flight schedules](block_clock.py)
· [Direct checks](test_charged_flight.py) · [Integer implications](BlockClock.lean)

## 1 · What do the owners receive?

Use all eight [Spindle settlements](manifest.json), LF manifest
SHA-256
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
Verify the files and both receiver digests. Observers 0 and
79 on L1 or 0 and 319 on L2 can compare the active reports.
The final signs stay local unless [exchanged](CLOCK.md).
Pooling preparations is an external comparison.

Follow the hand through the ordered contacts. It swaps at
each nonzero transfer on an odd total. Stop at every read
and track the next hand from the reset. On L2-9093 the
vacancy at 271 after write 4 passes to 268, then through
271 to 269, then back to 271. The successive owners record
minus on writes 5, 6 and 7. The hand resets at each of these
readings. Only the vacancy continues. Loom has the same
route with [different signs](../unison_loom/RETURN_FRINGE.md).
No outcome transfers between the two laws.

## 2a · One lost turn at a reciprocal exchange

Use the [Spindle response](CLOCK.md) through active write 52
or the earlier stop. In each same-write exchange require one
swap in either direction and the same respective loads at the
carried destinations. Keep a vacancy or double on the first
hand and a single on the other. The four L2 histories in
manifest order supply 329, 378, 407 and 359 pairs. The
reader determines the selection from Spindle contact words.

Fix the fractional low angle $\theta=\pi/6$ and the ratio
$\rho=(3+\sqrt5)/2$. Keep the ordered pulses and link
operations. Require the fractional low rotation before the
first port of each write. Allow additional **whole** low
revolutions between operations. Such a revolution leaves
the triplet unchanged and rotates the doublet by $2\pi\rho$.
This commutes with the port and link operations. Moving a
fractional turn across a port can change the triplet.

At the nominal rates let A and B be the projected amplitudes
from the triplet and doublet. An extra doublet angle z gives

$$
P(+)=|A|^2+|B|^2+\Re(2\bar A B e^{-iz}).
$$

Allow a common extra high angle x per write, and any opposite
additional angles at each exchange. With ages a and b the sum
of extra angles after losing f low revolutions is
$S=(a+b)x-2\pi\rho f$. Test loss of one on the charge alone
and loss of one on each hand. The first test also covers any
split with that sum. Every integer winding n of the low clock
gives $x=2\pi\rho n$ modulo a full turn. Cover the entire
circle, including the limits between these choices.

Apply the [linear score and conditional expectation bound](../unison_loom/EXCHANGE_SUM.md#2a--what-the-signs-resolve)
using the nominal **Spindle** forecast at zero extra angle.
For each closed interval in x, bound every pair using the
whole interval of S. Bisect any interval with log score below
$\log(100)+10^{-6}$ up to depth 15. All terminal intervals
clear this threshold for both losses. Rejection requires
rejecting the interval containing the true angle.

| Total lost turns f | Log score at x = 0 | Terminal intervals | Lowest terminal log score |
|---|---:|---:|---:|
| 1 | 40.086 | 64 | 4.6061 |
| 2 | 26.321 | 32 | 4.8434 |

At x equal to zero, zero loss scores zero and reversing the
one-turn loss scores 39.671. The 1% tail bound per test
assumes a common calibration across the four histories and
conditionally independent pairs. Signs do not control the
paths or settings. These are retrospective tests. The
$10^{-7}$ allowance in the support exceeds the discrepancy
seen in the [numerical check](flight.json). Floating point
evaluation adds no machine proof of rounding. These tests
leave other losses and other placements of the fractional
turn open. The [continuous flight comparison](flight.py)
uses its own pulse times.

## 2b · Two proper times at one clock rate

Choose a positive integer L. Use time units called blocks,
each lasting **2L** low revolutions. In these units one
home period is $P=108+e$ with $e=1/(24L)$. Thus each home
advances $216L$ whole turns and $1/12$ turn. Compare two
charts with identical placements, periods and appointment
times. A travelling hand loses either half a block or one
block of proper duration per flight relative to the chart
time. Denote the loss by $s/2$ for $s=1,2$.

### Appointments that leave room for both flights

Give home i integer offset $k_i$ in blocks. Use three slots
of width $P/3$. For each contact with slots u and v numbered
from zero, put $r_i=k_i+36u$, $r_j=k_j+36v$.
The [difference constraints](../unison_loom/APPOINTMENT_CHART.md)
give $|r_i-r_j|\le30$ simultaneously on all eight bookings.
The code checks every inequality. Pulse both hands and launch
the transfer at $\max(r_i,r_j)+2+e$ relative to the period
origin in this chart. This leaves at least two blocks after
both slots open for sending settings and more than three
before either closes. The first fractional low turn precedes
all pulses. Differences between successive pulse times within
a write are whole blocks.

Use the supplied bearings at radius 4 on L1 or 7 on L2,
light speed one, and scale factor $\exp(ht/P)$ with h zero
or 0.001. The physical distance across every contact stays
between 1.08 and 1.57 blocks through the last seal. For each
neighbour the time between successive commitment boundaries
exceeds the required light time by over 4.5 blocks. This
permits scheduled waiting, including the [returns through
home 264](ECHO.md). The construction times the appointments,
hands and commitments given the settings. It supplies no
local dynamics for the full gauge update or consent.

At the light crossing the loss exceeds one block. By three
blocks a constant coordinate velocity path has proper duration
at least $\sqrt{9-1.57^2}>2.5$. The maximal proper duration
varies continuously between these endpoints, by the
[geodesic formula](../unison_loom/APPOINTMENT_CHART.md).
Both losses are therefore possible by changing launch speed.
The earlier arrival waits. At home 271 the total available
time around the return is $3P$. The assigned proper durations
are $3P-2$ and $3P-4$. Their difference in home periods
tends to $2/108$ as L grows.

### How close are all the signs?

On a hand of age a, origin i, destination j and M swaps, the
extra low revolutions are $LJ_s$, where

$$
J_s=2(108a+k_j-k_i)-sM .
$$

Indeed the local offsets telescope. Each flight replaces
a period of waiting by a trip with the specified loss.
After the final active reset the terminal exposure has no
swaps. For the three legs at 271 the pairs of counts are
(275,274), (166,164) and (203,202). The sums 644 and 640
refer to consecutive exposures with resets.

Take $L=F_m$ and $p=F_{m+2}$ from the Fibonacci sequence,
$m\ge2$. The recurrence gives $p^2-3Lp+L^2=(-1)^m$.
Factoring with roots $\rho,3-\rho$ and using
$p-(3-\rho)L>L$ gives $|\rho L-p|<1/L$. A batch of L low
turns therefore leaves a residual doublet rotation smaller
than $2\pi/L$. The fractional rotation stays in its native
order relative to every noncommuting operation.

For two predictions differing by J batches the squared
overlap of the final unit vectors is at least
$1-\sin^2(\pi J(\rho L-p))$. To see this, write the
overlap as $1-w+w\exp(-2\pi i J(\rho L-p))$ for doublet
weight w and use $4w(1-w)\le1$. Condition on the settings.
Independent resets give a product of the sign laws. For
completeness, the affinity $\sum_y\sqrt{p_y q_y}$ of the
two laws of a sign is at least the absolute vector overlap,
by inserting the two projectors and applying Cauchy–Schwarz.
Affinities multiply. Applying Cauchy–Schwarz to the sum of
$|\sqrt p-\sqrt q|(\sqrt p+\sqrt q)/2$ bounds total variation
by the square root of one minus squared affinity. Hence

$$
\mathrm{TV}\le\frac{\pi}{L}\sqrt{\sum J^2}.
$$

This bounds the difference in probability of **any** decision
using the signs. The terminal signs may all be revealed.
Deterministic copying and commitment records cannot increase
the bound. For the historical schedule the proof uses the
exact calibrated response, including all late signs. It
needs no late floating point reconstruction of the field.

| Comparison across 10,163 active and 1,600 terminal signs | Sum of squares | Upper bound at $m=50$ |
|---|---:|---:|
| Either trial against nominal, using $J_1\ge J_2\ge0$ | 429995907338 | 0.000163742 |
| Between the trials, using $J_1-J_2=M$ | 20642 | 0.000000036 |

Here $L=12586269025$. The [integer checks](BlockClock.lean)
use $\pi<22/7$. The [tests](test_charged_flight.py)
independently accumulate elapsed time at every appointment.
At small L they also evolve five components through each
L2-9093 operation and resolve the two different predictions.

Increasing m makes both bounds arbitrarily small at a
nonvanishing proper duration difference. This is consistent with
the [exact two-frequency theorem](CLOCK.md). Its hypothesis
is equality of probabilities under one common time law.
Here each flight has its own duration and the comparison
is at finite precision. An independently justified winding
limit or a measured speed restriction could exclude these
examples. Large winding is a test of identifiability.

## A test without counting turns

**Proposed intervention.** Just after write 4, let home 271
release a probe and a light signal towards 268. Relay each
immediately in both directions. Count four round trips of
the probe and five of the signal. Record at 271 which count
finishes first. Require the two trial rules for loss on
every relaunch. Assume an independent light signal and
negligible turnaround delay. This adds an instrument and
changes the booking. Neither scheduled returns nor the
observed vacancy implement this race.

Let D be the initial physical separation in blocks. In the
steady chart a flight with loss b takes $(D^2+b^2)/(2b)$
by squaring the proper duration equation. Over the proposed
test the growth factor is at most $\exp(0.001\cdot24/108)
<1.001$. In either chart each flight lasts between the
steady answers at D and at $1.001D$. The lower bound follows
by integrating the required physical speed and using the
proper time inequality. A straight coordinate path gives the
upper bound on the time needed to reach the prescribed loss.
The light time is between D and $1.001D$.

Over $1.08<D<1.57$ each full-block flight takes less than
$1.11D$, each half-block flight more than $1.31D$.
Thus eight full-loss flights finish before ten light
crossings and eight half-loss flights finish after them.
The [numerical forecast](block_clock.py) solves for the
geodesics at each launch.

| Growth per period h | Full loss | Five light echoes | Half loss |
|---|---:|---:|---:|
| 0 | 10.736 | 12.977 | 15.472 |
| 0.001 | 10.808 | 13.046 | 15.617 |

The entries are trial durations in blocks. The owner only
needs the order. The test addresses these two flight rules.
Unknown delays or another speed law could change that order.

## Replay

~~~sh
python -B -m model.candidate_laws.unison_spindle.charged_flight
python -B -m model.candidate_laws.unison_spindle.block_clock
python -B -m pytest -q model/candidate_laws/unison_spindle/test_charged_flight.py
~~~
