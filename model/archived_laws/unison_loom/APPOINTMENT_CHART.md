# Can a fast clock hide its travel time?

**Yes, for all the measured hand probabilities.** In the
construction below a clock ticks continuously while travelling
freely between separated homes. Two partners have time to
exchange the inputs and decide on a swap. Both a steady
and an expanding chart preserve every sign probability,
including the [local seal signs](SEAL.md). They give the
same answer even on a complete history of these signs.

The extra rotations, locations and departure speeds are
supplied. This is a control for the [two-thirds test](APPOINTMENT.md).
[Holding launch speeds fixed](APPOINTMENT_FLIGHT.md)
gives a different, testable prediction.

[Calculation](appointment_chart.py) · [Offsets, limiting cycles and paths](appointment_chart.json)
· [Independent checks](test_appointment.py) · [Algebra](Appointment.lean)

## 1 · Which intervals overlap?

Use the [same settlements](APPOINTMENT.md#1--what-the-partners-can-verify).
Let each home use three equal windows per active period,
with an arbitrary starting offset. Assume the same offset
on each write within this trial chart. In units of a third
of a period, home i's slot s begins at $x_i+s$, counting
from zero within a write. On a directed edge from slot s at
i to slot t at j a width W of common time requires

$$
x_i-x_j\le 1+t-s-W .
$$

Include the reverse inequality on the reverse edge.
Around any cycle the left sides sum to zero. On L2-9093
use $17,28,22,9,14,2,17$. The six slot differences t minus s
are −2, −1, 0, 0, 0 and −2. Hence $W\le1/6$, a common
overlap of at most 1/18 active period. The same bound
applies to a uniform minimum one-way flight time if both
sides send during their own slots and receive by their ends.

| Largest achievable minimum overlap in active periods | 609 | 709 | 809 | 909 |
|---|---:|---:|---:|---:|
| L1, suffix 2 | 1/15 | 2/27 | 1/9 | 2/15 |
| L2, suffix 3 | 1/9 | 1/9 | 1/9 | 1/18 |

For each entry the [certificate](appointment_chart.json)
contains a cycle giving the upper bound and integer offsets
in units of the reciprocal denominator of the mismatch
$\mu=1-W$. The independent check solves the real linear
programme. The widths here belong to an assignment of
times. An overlap has no measured lower bound.

## 2a · Extra revolutions

A stationary hand at the [nominal calibration](MODULAR_CLOCK.md)
rotates by $\theta=\pi/6$ per active period. A hand at
$\Omega=\theta+2\pi n$ gives the same rotation at integer
periods. Let $\lambda=2\pi/\Omega=12/(12n+1)$ be the time
for one full revolution. Choose each home offset to be
$k_i\lambda$ with integer $k_i$. For a common window of at
least m revolutions the exact constraints become

$$
k_i-k_j\le\left\lfloor(1+t-s)(12n+1)/36\right\rfloor-m .
$$

Successive relaxation of the directed constraints gives
integer offsets in all eight cases. For a two-revolution
window the first common n is 42. For four revolutions it is
78. The same six-edge cycle above, with floors taken on each
edge, excludes every smaller nonnegative n for each choice.
This minimum only applies to these windows, equal thirds
and this integer grid.

Use n equal to 78. Allow each hand to lose exactly one
revolution of proper duration relative to chart time on
each exchange flight. It rests at a home otherwise.
A hand aged a, originating at i and read at j after M
flights, then measures

$$
U=a+(k_j-k_i-M)\lambda,\qquad
\Omega U=a\theta+2\pi(na+k_j-k_i-M).
$$

This [identity](Appointment.lean) holds for every itinerary.
The central rotation commutes with all the recorded block
operations, including transport. With the same settings
the sign probabilities agree exactly. Local delivery adds
integer periods at rest and preserves this equality. The
identity concerns a continuous interpolation of the recorded
clock. It supplies no evidence for 78 physical revolutions.

## 2b · Can the flights actually be made?

Set light speed to one and use a flat spatial chart with
scale $e^{ht}$ and $h=0$ or $0.001$ per active period.
In each history take the earliest assigned local opening
as the reference for scale. Put the homes at their supplied
[unit bearings](MOMENTS.md) times comoving radius
$4\lambda$ on L1 and $7\lambda$ on L2. Translate by any
receiver's position to centre its own view. The assignments
describe a finite set of directions and ranges on a shell.
They do not establish populated volume, a physical edge of
space or a force.

For every link of comoving length d, at every assigned time
through the final seal, the physical length lies between
$1.086\lambda$ and $1.570\lambda$. At the start of the
common window, both sites send the inputs for comparison.
Light can cover the length within $2\lambda$. Both have
the same load and opening information by then. Allow
instantaneous local computation. For an odd transfer, both
hands now depart. The next $2\lambda$ are available to reach
the other end. The reversible port and link operations are
conditioned on the [same calibration](EXCHANGE.md).
A payload from a previous commitment can reach its next
receiver by the next boundary in the chart, with at least
0.034 periods to spare. Early messages may wait.

At launch t the null flight takes more than $\lambda$.
For a journey lasting $2\lambda$ the coordinate straight
path at constant coordinate speed has physical speed below
$\sqrt{3}/2$ and proper duration greater than $\lambda$.
Thus the loss on the maximal proper time path falls from
more than one revolution at the light limit to less than
one at $2\lambda$. Continuity gives a timelike geodesic
with exactly the required loss. The [proper duration](TRAVEL_CLOCK.md)
for elapsed time b on the expanding branch is

$$
U=\frac{2}{h}\operatorname{asinh}
\sqrt{\sinh^2(hb/2)-\tfrac14 h^2d^2 e^{h(2t+b)}} .
$$

At zero rate use $\sqrt{b^2-d^2}$. Solve $b-U=\lambda$.
The tests also integrate velocity and proper rate directly
on every edge and write. In L2-6093 the assigned trip from
16 to 32 takes 0.01455 periods each time in the steady chart.
In the expanding chart it takes 0.01457 at the first
appointment and 0.01774 at the last. These are available
flight times under the chosen rule whether or not a hand
crossed on the particular visit. The signs cannot distinguish
them if the speed is adjusted.

This times the contacts, hand comparisons and commitment
deliveries. It gives no local construction for the remaining
gauge dynamics, consent collection or gravity. In particular
the calibrated sign law is held fixed. No extra measured
channel in the archive times these geodesic flights.

## Which additional reading would distinguish the clocks?

Use [home 42 on L2-8093](SEAL.md) just after the last active
reset. It has the even analyser with no further port turns.
At fraction x of one period the two forecasts of plus are
$(1+\cos(\theta x))/2$ and $(1+\cos(\Omega x))/2$. At
one third and two thirds they agree because 78 is divisible
by three. At one quarter the predictions are **99.57% and
0.43%**. This separates these two frequencies. Other
windings, including multiples of four, can evade that check.

This is a proposed intervention with an independently timed
read. It would disturb that hand. No fractional reading
appears in the actual histories and the ordinary appointment
numbers cannot supply this calibration. The [replay](APPOINTMENT.md#replay-an-exchange)
keeps the forecast separate from the observations.

An alternative uses the [two-frequency theorem](APPOINTMENT_PROPOSAL.md)
at the existing reset and seal events. The extra frequency
is a proposed instrument. The current records identify 108
eligible intervals.
