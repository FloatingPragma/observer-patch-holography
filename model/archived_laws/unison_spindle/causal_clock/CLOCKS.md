# What can the clocks tell us about gravity?

**On L2-111093 two specific moves bound a stationary clock ratio.**
Home 298 sent a vacancy to 133 at write 1. Home 133 sent one to 298
at write 166. If both transfers occur within their endpoint writes,
the coordinate period of 133 must be less than 83/82 of the period
of 298. A static gravitational interpretation would limit a source
under additional assumptions on the stations and the exterior.
Zero source remains compatible.

[Returns and interventions](README.md) · [Detector readings](records.json) ·
[Timing tests](cones.json) · [Period intervals](exterior.json) ·
[Finite implications](Windows.lean) · [Checks](test_records.py)

## 1 · What sets the return label?

In the twelve original L2 Spindle histories, the numbers of simple
retraces at outward lengths 1, 2, 3, 4, 5 and 7 are respectively
1,632, 443, 114, 40, 7 and 1. At an intermediate home the first
possible departure costs one label if its slot precedes the arrival
slot and zero otherwise. On the reverse leg the order reverses.
The two contributions add to one. At the turnaround the same slot
recurs one label later. Thus a retrace with $n$ steps out crosses
$n$ sender labels plus one for each missed departure slot.
[Lean](Windows.lean) checks the induction step `nest`.

The [reader](records.py) counts 508 extra waits across the
overlapping routes. The [independent check](test_records.py)
visits every intervening local slot and verifies the actual held
load and partner, counting skipped opportunities directly. On
L2-111093, a double from 265 reaches 111 in seven moves and
returns to 265. The local labels at 265 are 11 and 19. One
missed departure accounts for the extra label. This is an
accounting identity conditional on the path and the holds.
A conversion of the duration to distance would require a signal
and a bound on the waiting that occurs *within* each write.

## 2a · Does a separate detector see the transfers?

Use the [meter calibration](../../unison_loom/BALANCE.md).
Give each selected transfer weight equal to the signed gain of
the lower home, once even if shared by multiple routes. Elsewhere
use zero. Denote the weights by $W$ and all actual gains by $J$.
Select from the recorded load words. With $B$ the oriented edge
by ring incidence scaled by two over ring length, read

$$
z=(2\,\Im\mathrm{tr}_3-3\,\Im\mathrm{tr}_2)/5,\quad
F=\mathrm{close}-(\mathrm{lo}+\mathrm{hi})/2+zB^\top .
$$

Under the equal independent Gaussian errors and no feedback,
the opening contrast selects the winner independently of the
average. Condition on the contrasts and transactions. The calibrated
mean of $F$ is $J$. The variance of $\langle W,F\rangle$ is
$6\|W\|^2+(39/25)\|WB\|^2$. The second term includes shared
loops. The detector test uses neither a saved link trajectory
nor a chosen noise realization.

| Selection | Predicted sum | Measured sum ± one standard error |
|---|---:|---:|
| All distinct transfers | 5,603 | 5,777.04 ± 189.57 |
| At least two outward steps | 2,719 | 2,803.83 ± 132.48 |
| First reverse move | 2,237 | 2,364.83 ± 119.23 |
| All return legs | 3,062 | 3,179.06 ± 140.00 |
| Original timing minus one write later | 7,615 | 8,110.16 ± 310.78 |

In the last comparison omit the final write from both arms,
then subtract the same mask delayed by one write. Form the
difference mask before evaluating its noise. The overall gain
is $1.031\pm0.034$. These overlapping tests resolve a pooled
direction and timing. They give no precise analogue reading for
an individual vacancy.

## 2b · Two transfers and two unknown origins

For home $i$ let $o_i$ be the epoch of the first opening and
$P_i>0$ the constant coordinate period of a local write. Assume a
send from $i$ to $j$ at label $k$ must begin after the sender's
opening and arrive by the receiver's close, with positive duration.
Let the reverse direction occur at an earlier label $l$. Then

$$
o_i+(k-1)P_i<o_j+kP_j,\qquad
o_j+(l-1)P_j<o_i+lP_i .
$$

Adding gives $(k-l-1)P_i<(k-l+1)P_j$. No matching identity of
the two carriers or reciprocity of travel time is needed. The
two recorded words at contact 199 give $i=133,j=298,k=166,l=1$.
The bound is one-sided. The other contacts below use a stronger
assumption about each comparison.

**A limit on persistent drift.** Suppose every matching pair of
neighboring writes overlaps, and their durations may vary but
are bounded by $M$. Closing times differ by less than $M$ on
each adjacent pair. Across a path of $D$ edges, the accumulated
durations between two matching closes can differ by less than
$2DM$, since only the two endpoint differences survive
([`drift`](Windows.lean)). Divide by the number of intervening
writes to bound the difference of average periods. A persistent
difference cannot survive arbitrarily many such matched exchanges
at fixed $D,M$. The finite histories have a last exchange.
This argument assumes a common coordinate for the comparison
and says nothing about unequal rates after service ends.

### A static exterior as a conditional test

The [two exterior balances](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3281)
give $f=1-2\mu/r$ and lapse proportional to $\sqrt f$ for a static
spherical description with increasing area radius, regular centre,
zero cosmological term, rest balance throughout, a radial boost
balance outside and vanishing measured exterior stress. See also
[static mass flux](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean)
and [the fixed-volume premise](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean).

Assume equal proper ticks, stationary 133 at $R$ and 298 at $2R$,
and this exterior. Put $x=2\mu/R<1$ and $r=P_{133}/P_{298}$.
Then $(2-2x)r^2=2-x$. The [`exterior` implication](Windows.lean)
gives $x<165/3527$, about 0.0468. This is a bound for the specified
placements only. No area radius, mass or gravitational attraction
was measured in the experiment.

A [control](exterior.py) assigns the other stations arbitrary radii
in that interval. Centre each active period sequence of length $T$
at a common trial epoch. Every label then has common time available
of at least $(TP_{\min}-(T-2)P_{\max})/2$. A positive amount
allows a sufficiently short finite sequence of ordered contacts.
The examples at $x=0$ and $0.04$ pass all appointment windows.
The example at $0.05$ violates the two transfers alone. This
check sets no flight distance. The independent clock rate ratio
of inner to outer would be 1 or $\sqrt{0.96/0.98}$ in the two
surviving examples.

The [entropy stationarity argument](https://arxiv.org/abs/1505.04753)
motivates a different way to establish the balance. The
[entanglement first law](https://arxiv.org/abs/1305.3182) motivates
comparing an entropy change to a modular response on the same
region. The transfer gain and pulse power here establish neither
fixed-volume stationarity nor an independently normalized stress
reading. A verified balance and the associated source and area
calibration on this law could establish the indicated observer
prediction by the finite chain.

### All 320 clocks

Now require each appointment to exchange both current inputs
inside both endpoint writes, in each home's slot order. For any
within-write ordered path from $i$ to $j$, the start of $i$'s
write must precede the end of $j$'s. This suffices for arbitrarily
short positive contacts. At each step begin at the later of the
two ready times. With zero durations this propagates the latest
opening along paths. The finite minimum strict margin permits a
positive duration throughout. Service order supplies precedence.
It gives no measured time between adjacent slots.

With constant periods the inequalities are affine in the
label, so the first and last labels suffice. Optimize the two
directions separately with one reference period equal to one
and one reference origin zero. On L2-111093 this gives

$$
0.94102<P_0/P_{319}<1.06280 .
$$

The [checker](exterior.py) verifies 24 pairs of certificates.
Each directional supremum lies between a feasible integer schedule
and a weighted sum of constraints with width below $10^{-6}$.
For the rounding remainder let $q=T/(T-2)$. At graph distance
$d$ from the reference, adjacency gives $P\le q^d$ and
$|o|\le d q^d$. The checker bounds every residual coefficient
using these estimates in rational arithmetic. Doubling the
numerator period breaks the selected witness as a control.

### Can an interaction set the local lapse?

Keep the proper hand step fixed. Test a coordinate period of
$1+b p_i(t)$, $b\ge0$. Let $h_{ij}$ be the largest cumulative
$p$ at $i$ before a write minus that at $j$ through the write,
over the same within-write paths. The constraint is now
$o_j-o_i>b h_{ij}-1$. A cycle of mean $m$ forces $bm<1$.
A potential $z_j-z_i\ge h_{ij}-m$ proves sufficiency by taking
$o_i=bz_i$. The [reader](cones.py) checks both the cycle and
the potential and constructs a schedule below the threshold.

For $p$ the sum of the three squared incident gains, the sharp
common interval on all twelve Spindle histories is
$0\le b<4/53$. The binding cycle on L2-111093 is

| From | To | Local label | Cumulative difference |
|---:|---:|---:|---:|
| 146 | 154 | 153 | 26 |
| 154 | 158 | 41 | 3 |
| 158 | 297 | 127 | 18 |
| 297 | 146 | 44 | 6 |

These are paths, possibly with intermediate homes. Summing
eliminates all four offsets. [Lean](Windows.lean) checks this
step and the potential implication. The tests check the integer
potentials for every path on all twelve histories.

With $p$ the sum of the three squared mean electric impulses,
the numerical threshold is about 0.05415. The proposed coordinate
duration $\exp(p/48)$, reciprocal to the earlier [endpoint
lapse](../OVERLAP_CLOCK.md), admits a schedule on all twelve.
Multiplying the exponent by ten fails on all twelve. Uniform
periods pass too. The mean impulses are calculated with the full
calibrated interaction from the first recorded contrast and
all transfer words. An independent calculation agrees within
$2.82\times10^{-9}$ through write 52 or the earlier stop. There is
no independent late error bound on the floating point replay.
These are tests of proposed conversions to coordinate time.
They give no measured value of $b$ or physical redshift.
