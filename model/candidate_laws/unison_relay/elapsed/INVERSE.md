# Recovering two rotation increments from first signs

**Thirteen of twenty returns resolve both increments within 0.01
nominal periods using the original port angles.** Five more do
so with an extra detector setting, even allowing the last duration
to change in that setting. The other two put precise bounds on
the total but cannot separate the increments with this apparatus.
These are repeatable laboratory measurements of the model's
rotation. A single uncontrolled sign gives less information.

[Plan](PLAN.md) · [Acquisition](runs.py) · [Inverse calculation](inverse.py) ·
[Forecast and covers](forecast.json) · [Checks](check.json) ·
[Independent tests](test_elapsed.py)

## 1 · Preserve the released history

Start with the [two ordinary L0 panels](../strings/HEAT.md).
Track the initial owner of every hand. A changed load exchanges
the two hands across that contact even on an even-total meeting.
A change during the write followed by a closing single gives
a read and reset. Discard that initial label from later searches.
The original words and slot order suffice. A separate calculation
[walks backwards](ordinary.py) from each detector through the
arriving hands. Both give the same paths.

Include every initial hand back at its origin A for its first read
on write 2, with a different home B at the first close. This
requires access to the agreed journal. A local observer at A alone
can read its sign immediately but cannot deduce the entire route
from that sign. The controlled follow-ups set phase $j\pi/2$ at A,
then vary just the uniform input of the returning hand's detector.
Every trial starts at opening. The first two writes match the
original ballots, appointments, loads, contact words, offer
readings, closing meters, ring readings and all other signs. A sign
can affect subsequent visits, so the run continues to its own stop.

## 2a · Use the rotations that actually occurred

The apparatus supplies the [port axes](../../chime/ports.py),
[link rule](../../unison_loom/connection.py), initial rays,
[free generator](../../unison_spindle/law.py), detector and
controlled phase. Use radians $\omega=\pi/6$ per nominal period,
$\rho=(3+\sqrt5)/2$. The modular reference interval per active
origin write is $\pi/(6\ln 3)$. The unknowns $x,y$ are separate
rotation increments in nominal periods.

The [reader](inverse.py) takes only the first two opening offer
pairs, slots, the address layout and contact words. It rebuilds
the pulse from $(lo-hi)/\sqrt{12}$ and the two rank-one port
projectors. The first link is the first pulse. The next link
uses the first recorded gain and the oriented pentagon products
to compute its prescribed drift. Multiply the pulse at every
visit and the directed link only on a crossing. On arrival
continue at the next slot. Call these products after the free
turn $U_1,U_2$. There is no access to simulator links or hand
vectors. All matrix computations in this inversion use 144-bit
ball arithmetic on the recorded floating-point inputs, with the
ideal calibrated equations.

Let $P_0$ project onto the port-1 axis in the triplet and $P_1$
onto its transverse plane. Use $e_0$ in the triplet and $e_3$
in the doublet, indexed from zero. Define

$$
 a_{rs}=e_0^\dagger U_2 P_s U_1 P_r e_0,\qquad
 b_0=\chi e_3^\dagger U_2 U_1 e_3,
$$

where $\chi$ is one at even homes and $-i$ at odd homes. In
this formula the projectors act on the triplet. The code can
extend the complement to the doublet because all products preserve
both blocks. The complex contrast is

$$
 z=\bar a b=\sum_{r,s=0}^1 \bar a_{rs} b_0
 e^{-i\omega[(\rho-r)x+(\rho-s)y]} .
$$

The detector predicts $p_j=|a+i^j b|^2/4$. Since $|b|=|b_0|$
is known and nonzero, the entire scan is determined by $z$.
Three readings give

$$
 \Re z=p_0-p_2,\qquad \Im z=p_0+p_2-2p_1,\qquad
 |a|^2+|b|^2=2(p_0+p_2).
$$

**Withhold $p_3$.** Eighteen bisections of each detector uniform
bound its threshold to $2^{-18}$. Add $10^{-9}$ per endpoint.
Before any fourth-phase acquisition freeze both the sinusoid
forecast $p_0+p_2-p_1$ and the prediction from the measured
operations with $x=y=1$. All twenty fourth brackets strictly
contain the latter prediction. It also falls in every sinusoid
forecast. The former relation alone tests the detector form,
independently of the elapsed times. The [checks](check.py)
separately recover each unaltered detector uniform from the run
recipe and compare its actual sign. No draw enters the inverse.

### Retain all timing possibilities

Search $[0,2.1]^2$ without equating the two times or selecting the
root nearest one. For context, [two-frequency uniqueness](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean)
requires agreement of two individual phases. Here only the
projected interference is given. Irrationality alone does not
supply those phases.

Each real or imaginary second partial of $z$ has absolute value
at most $(\rho\omega)^2<2$. Combine the scalar doublet phase with
the two conjugate triplet rotations. Each differentiated factor
has generator norm at most $\rho\omega$, and all undifferentiated
factors have norm at most one. For a box of half-width $r$ the
Taylor remainder per component is therefore at most $4r^2$.
Intersect the linear image plus remainder with the measured
rectangle. When the central Jacobian is invertible, also intersect
its inverse image with the box in $x,y,x+y$ separately. At depth
12 recheck the contrast and sum of powers. [All surviving
cells](forecast.json) are outer bounds, including disjoint branches.
For two paths both mixed coefficients are below $10^{-20}$ in
sum of magnitudes. Bound their entire contribution by this sum
and cover $x+y$ on $[0,4.2]$ directly at depth 20.

On 17 returns this excludes a loss of 0.01 in total, on 15 it
excludes a change of either sign of 0.01 in total, and on 13 it
excludes either leg changing by 0.01. All covers include (1,1).
In a separate inverse sensitivity check, synthetic brackets at
(0.9,1) retain those increments and exclude total two on all
twenty measured paths. These altered durations are mathematical
controls, not additional physical runs.

### Five genuine aliases and two controls

For the five isolated alternatives the [solver](alternatives.py)
locates a second root with the same complex contrast as (1,1).
To verify existence, take a candidate $c$, its invertible real
Jacobian $J$ and the square of radius $10^{-9}$ around $c$.
Bound $J^{-1}(z(1,1)-z(c)-\text{remainder})$ componentwise
using the same Taylor estimate. Both components lie inside that
radius. The corresponding continuous map of the closed square
into itself has a fixed point, hence the contrast agrees exactly.
The equality is for this detector at every preparation phase.

| Opening | Alternative outward | Alternative back | New predicted $p_0$ at (1,1) | At the alternative |
|---|---:|---:|---:|---:|
| 202612299 | 1.111036 | 0.861689 | 0.1644123 | 0.1466020 |
| 202612329 | 1.221754 | 0.811555 | 0.0000807 | 0.0000550 |
| 202612361 | 0.967463 | 1.053869 | 0.0100985 | 0.0110573 |
| 202612379 | 1.201159 | 0.780206 | 0.2051875 | 0.2014975 |
| 202612396 | 1.397657 | 0.262604 | 0.1004807 | 0.0854881 |

For 202612270 and 202612408 the hand leaves on its first slot,
arrives on the peer's last slot and uses port 1. Both first
operations commute with the free turn. The two increments then
combine before any other operation. For example (0.5,1.5)
and (1,1) agree even if the last contact is changed.

## Change the detector and challenge the time assumption

In the [paired follow-up](EXTRA_PLAN.md) increase the magnitude
of the last local port angle on write 2 by $\pi/2$. Change only
the detector home's own error by $\pi/\sqrt2$ in the appropriate
direction, preserving the winner. All appointments and gains
through the read agree. For 202612299 this is the arrival contact
itself. In the other six cases it acts after arrival. The offer
is chosen at opening, so its physical effects may precede arrival.

The [new phase-zero thresholds](check.json) distinguish all five
predicted alternatives **if both rotations transfer**. With only
the outward increment shared, a [sign change](transfer.json) in
the shifted probability minus the measured threshold over a range
of second increments restores every alternative. The endpoints
bracket the full observation for every first increment in the
certified alternative box. One cannot infer the same final
duration from matching contact words alone.

The [last test](TRANSFER_PLAN.md) uses two more signs at phase
$\pi/2$ per case. The uniform inputs straddle the independent
nominal prediction. All seven pairs returned plus then minus.
For each original cell that could differ by 0.01, keep its first
interval and allow the shifted second interval anywhere from 0
to 2.1. [Subdivide](transfer.py) and discard only when one of
the two shifted probabilities misses its measured bracket.
All such cells are excluded on the five cases, with both
sum-only controls still ambiguous. This recovers the **original**
increments to within 0.01 in 18 cases. The last duration in
the changed detector is a nuisance parameter.

## 2b · Limits of this clock

The comparison assumes transfer of the first increment and that
altering the initial phase does not change elapsed time within a
setting. Fixed port and link calibration is essential. Without it
even a full phase scan can absorb a clock change into an unknown
block rotation, as [the three-write analysis](AMBIGUITY.md)
demonstrates. The [geometry calculation](GRAVITY.md) uses the
original three-phase bounds alone. It does not assume the extra
angle leaves the clock unchanged.
