# Can a freely moving clock at 8 use the least possible energy?

**2a and 2b · Opening 1486.** On the [96 signed comparisons](README.md),
19 can enclose two disjoint runs of door choices at 8.
They test a proposed physical clock even if 8 sends no clock reading.
The test requires an independent calibration at 19 and a specified interpretation
of the door choices. Nothing here assigns an energy to a grant.

## A comparison using only one period bound

Take the burst starts defined in the [reader](read.py). Retain those at 8
which have both a preceding and a following start at 19 along signed paths.
Between the first and last retained starts, inclusive, 8 issues 344 payments.
Every three consecutive issues name three different recipients.

Let $[a_i,b_i]$ be the bracket in 19's starts of the ith issue at 8.
Find the earliest j with some $i<j$ such that
$$
 k=j-i\ge 2(b_j-a_i).
$$
It suffices to retain the smallest $i-2a_i$ so far. Reverse the list and
negate and exchange endpoints for the second search. The [check](read.py)
exhibits two runs with disjoint ordered enclosures on every trial.
One ends no later than the other begins, even at 19.
This search uses the completed comparisons. It is a consequence of the
recorded order, not one of the forecasts for the new settings.

Suppose each relevant gap at 19 is at most P in proper time.
Suppose also that one of these two enclosures bounds the proper duration
of its included run at 8 by the proper span at 19.
This last property holds if 19 maximizes proper time between the enclosing
events and all transfers are causal. It also follows under the following
different conditions.

Use the plane $ds^2=F(u)^{-2}(-du\,dv+dX^2)$ with F positive, smooth and
nondecreasing. All matched paths stay in this region. Observer 19 stays at
$u=v=U(t), X=0$ with proper time t, so $U'=F(U)$.
Let 8 follow one future timelike geodesic with proper time s, allowing any
initial velocity and direction. Put $J'=1/F^2$.
The null Killing field $\partial_v$ gives constant $q=ds/dJ>0$.
Normalization then gives $dv/ds=q+|dX/du|^2du/ds\ge q$.
Both v and J are nondecreasing on every causal path. Hence
$$
 \Delta s\le \min\{\Delta U/q,\ q\,\Delta J(U)\}
 =\min\left\{\int F(U)\,dt/q,\ \int q\,dt/F(U)\right\}
$$
where the integrals use the enclosing interval at 19.
If $F(U)\le q$ throughout the first enclosure, use the first integral there.
Otherwise $F(U)\ge q$ throughout the second and the second integral suffices.
Which run earns the bound can depend on the unknown plane and motion.
In either case some run of k gaps lasts at most $kP/2$ at 8.

## What an autonomous instrument would cost

Require a single fixed detector with certain outcomes on one autonomous
evolution in 8's proper time. Use copies stopped independently or verify
that the intermediate readings preserve the undisturbed marginals.
Include the timing, power supply, memory and any participating controller
in that evolution. The same generator bounded below and the same mean
excitation above its lower bound must apply to both runs.
Then the [three-reading inequality](../TRIPLE.md#a-run-of-three-repeating-labels)
gives $\bar E_8\Delta s/\hbar\ge 2\pi k/3$ and therefore
$$
 \boxed{\bar E_8 P/\hbar\ge4\pi/3.}
$$
Use the upper end of a calibration interval for P. The estimate allows
irregular gaps at both sites and arbitrary nonnegative signal delays.
A separate energy budget below this threshold would refute the combined
interpretation. Without autonomy the external grants could pay for the
changes. A deterministic turn of the three doors already explains the
sequence of labels. It does not by itself establish the quantum hypotheses.

## The grants enter the selected runs

The [reader](read.py) checks this separately from selecting the enclosures.
In the full sequence at 8 there are **425,680 overlapping runs** across the
96 trials satisfying the displayed density inequality. For each end j,
count the earlier $i-2a_i$ no greater than $j-2b_j$.
For a grant logged after n signed entries use index n for its place
immediately before the next zero-based entry. Match this place in the
local book, without treating it as a timestamp.

Every qualifying run includes a grant from its first issue through its last.
In 1,360 the latest such grant is immediately before the first issue.
The other runs have one strictly after the first issue and before or at
the last. These are counts of overlapping intervals, not independent samples.

Thus the chosen cuts do **not** isolate an undriven relay. An external
controller could advance a pointer one door for each unit spent.
The signed order distinguishes the payments, but gives no positive lower
bound on their separation in proper time. In particular three orders
within a single service visit cannot be assigned three equal dates in a
finite-energy interpretation with three certain distinct readings.
Including a controller in a physical model requires proving that the
combined instrument admits one generator in the stated time variable.
Merely recording its grants does not establish that.

## Can one take equality for the full sequence?

Now require the plane and motion assumptions above and **equal** proper
periods at 19. Repeat the enclosure procedure separately at each interior
site treated as free. For a clock issuing at equal proper intervals,
$J(u)$ at its issues would be affine in issue number.
At 19, $dJ(U)/dt=1/F(U)$ is nonincreasing. The corresponding dates in
19's periods would therefore be convex in issue number and would belong
to the observed brackets.

The reader finds two ordered secants, the first strictly above r and the
second strictly below r, even allowing closed brackets. The comparison
slopes below were selected after the runs. In each row they work on every trial.

| Site | 8 | 21 | 38 | 23 | 10 | 3 |
|---|---:|---:|---:|---:|---:|---:|
| r | 3/5 | 6/5 | 6/5 | 4/7 | 7/6 | 5/4 |

Indeed an earlier $a_j-rj>b_i-ri$ and a later
$b_m-rm<a_l-rl$ with $i<j\le l<m$ certify the reversal.
This contradicts convexity. It rules out equal issue spacing at each site
under the stated hypotheses, independently of the proper period chosen there.
At 8 the full 343 gaps consequently require
$$
 \bar E_8 S/\hbar > 2\pi\cdot343/3 + 16/3-5\pi/3
$$
by the [unequal gap bound](../TRIPLE.md#a-run-of-three-repeating-labels),
where S spans the full run at 8. This does not exclude equal spacing on
a shorter run. A [duration estimate](DURATION.md) bounds S independently
of the issue gaps.

The independent proper period, free motion and passive detector remain open.
Neither the required excitation of an entire instrument nor the count of
its door changes identifies a particle or measures its rest energy.
