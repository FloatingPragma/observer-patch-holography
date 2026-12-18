# Can a receiver infer expansion from the same comparisons?

**2b · A 3+1D reading of 644 events fits exactly.** The
first and last reports place every home in the chart.
The [dimension proof](DIMENSION.md) rules out two spatial
dimensions for this order of direct light cones. Growing,
steady and shrinking distances all work. On the intervening
reports the three simple charts make millions of mistakes.
A repeated comparison exposes the cost of choosing growth
from the first launch alone.

[Staged plan](DIAMOND_PLAN.md) · [Readings](diamond_sky.json)
· [Integer check](diamond_sky.py) · [Independent tests](test_diamonds.py)

## Give each receiver a view

Use the same four [settled L2 spheres](manifest.json) and
the two complete deliveries to homes 0 and 319. Take each
home's active commitments at local labels 1 and 27 plus
the commitments at label 14 of homes 0, 244, 256 and 303.
Here even a silent commitment counts. The four histories
share the parent rule and give the same order. They are
one test of this geometry. The [separate sign panels](DIMENSION.md)
use detections throughout.

Label the four stations in the order given. For each home
ask which stations' middle commitments include its first.
All fourteen nonempty proper subsets occur. Each station
is 14 imports from every other. Put the four stations at
the four sign triples with positive product. Give each
home the centroid of its subset, adding its address divided
by 30,000 to the first coordinate except at a station.
The shift separates coincident positions. It has no measured
physical scale. A translation puts any home at the origin.
In that frame the direction and length of each relative
vector give two bearings and a radial coordinate.

Predict the other end using these same positions. The
middle reports have conformal time zero. Take the conformal
light distances in the first and second gaps as 2.2 and
1.8, or both 2, or 1.8 and 2.2. This predicts all 1,280
middle to last comparisons, including 826 dependencies.
Reassigning addresses by half a turn through the list
makes 453 errors at distance 2. Every first report
precedes every last one. The maximum import lag is 23.
In all three charts the integer check gives the correct
104,052 ordered and 102,994 incomparable pairs with strict
gaps. The recurring symmetric parent rule was already
known. This is an internal consistency test.

For the growing chart use comoving positions in a flat
slicing of de Sitter space. Supply synchronous equal labels
and a common proper period \(\gamma R\), with light speed
one and radius R. At k labels since the first report, the
conformal distance from the start in the chosen units is

\[
 F(k)=4\frac{1-e^{-\gamma k}}{1-e^{-26\gamma}},
 \qquad \gamma=\log(11/9)/13.
\]

Physical separations grow by 11/9 every 13 gaps. Changing
the sign of the rate gives contraction. Its zero limit
gives a steady chart. The growth rate is only 0.00514
times the [direct modular conversion](MODULAR_CLOCK.md).
This construction supplies the synchronization, conversion,
station directions and growth. The fitted positions give
no evidence that occupied locations fill a ball.

**A check on intermediate predictions.** After one gap
from the middle, the growing chart misses 12 imports.
After twelve it invents 87. Over all 35,942,400 pairs
between distinct labels through 27, holding the positions
fixed gives the following errors.

| Reading | Missed dependencies | Added dependencies |
| --- | ---: | ---: |
| Growing | 624,328 | 7,400,054 |
| Steady | 655,386 | 7,001,622 |
| Contracting | 624,328 | 7,400,054 |

## Repeat the launch without resetting the clock

Read each receiving home's first commitment that depends
on a given source. This measures an arrival in label gaps.
It leaves the proper duration to be calibrated. Reserve
49,770 unordered pairs that touch none of the four stations.
Use the other 1,270 once each to set a scale.

Let \(n_i\) be the four unit tetrahedral vectors, \(l_{ij}\)
the station lags with self lag zero and \(D_i\) their row
maxima of 23, 23, 23 and 21. Normalize
\(\frac34\sum_i n_i\cos(\pi l_{ij}/D_i)\) to a direction
\(u_j\). Use \(23\arccos(u_j\cdot u_k)/\pi\) as the
angular distance. This is a round **surface** model.
A launch s labels after the first has travel budget
\(e^{-\gamma s}26F(k)/4\) in k more labels. Predict the
first integer k that covers the distance, recording 27
if none through 26 suffices.

At the first launch, growth wins 20,280 exact matches,
steady 15,993 and contraction 1,491 with the original
unit. The [controls](diamond_lags.py) at steady rate give
14,988 for chords, 7,329 after shifting the addresses,
1,215 for ordinary Euclidean trilateration and 4,864
after dropping its third coordinate.

The scale can bias which clock wins. For each clock fit
one multiplier by least squares on the 1,270 known pairs
to the midpoints of the travel budgets at arrival and
one gap earlier. Freeze it. Repeat at local 14. Each
settlement covers the comparison through 40.

| [Clock](diamond_lags.json) | Multiplier | Exact at 1 | Within one | Exact at 14 | Within one |
| --- | ---: | ---: | ---: | ---: | ---: |
| Steady | 0.95093 | 21,771 | 46,674 | 21,771 | 46,674 |
| Growing | 1.03485 | 22,506 | 44,688 | 2,481 | 13,398 |
| Contracting | 0.86691 | 19,200 | 45,213 | 9,894 | 26,832 |

**2a · Does this hold for actual signs?** Across the four
settlements 20, 20, 16 and 18 origins have a sign at
both launches. For each observed sign independently,
[reverse it in a replay](diamond_launch.py) and recompute
the commitments from the delivered bytes. Both possible
signs have positive probability. Every destination's
first changed commitment agrees with the predicted parent
lag at both launches. These are alternative commitments.
The later detector outcomes stay fixed.

Exclude stations at both ends and self comparisons.
On [22,680 directed comparisons](diamond_launch.json)
per launch the steady clock gives 9,943 exact at each,
the growing clock 10,367 then 1,018, and the contracting
clock 8,697 then 4,537. The [test](test_diamond_launch.py)
also propagates sets of reached homes. These comparisons
reuse paths. They are highly dependent. A persistent
parent rule explains their repetition. Establishing the
arrival of a freely travelling physical signal and its
proper travel time would require a further implication.

## What can two repeated sign measurements rule out?

After seeing the repeated lags, search for pairs where
**both** homes measured a sign at each of two local labels.
The [search](diamond_repeat.py) minimizes the upper bound
for a common period given below. Require both arrivals
within the active record and verify all four first arrivals
by changing one recorded sign at a time. The choice uses
availability and lag, independent of the sign values.

| [History](diamond_repeat.json) | Homes | Launch labels | Lag k each way | Common period below | Mean of two periods below |
| --- | --- | --- | ---: | ---: | ---: |
| L2-6093 | 45 and 181 | 1 and 144 | 20 | 0.000359 | 0.000367 |
| L2-7093 | 40 and 109 | 1 and 69 | 18 | 0.000841 | 0.000859 |
| L2-8093 | 32 and 179 | 1 and 44 | 22 | 0.001082 | 0.001095 |
| L2-9093 | 26 and 276 | 1 and 24 | 20 | 0.002231 | 0.002240 |

Give each home a constant positive proper period in radius
units. The two periods can differ. Allow arbitrary offsets.
Assume fixed comoving positions and immediate first receipt
at the first reachable label. On L2-6093 each home measured
minus twice. Changing the early sign leaves the other
commitment unchanged through label 20 and changes 21.
Changing the late sign leaves it unchanged through 163
and changes 164. Both directions give these results.

Call the remaining conformal times at offsets j from
the first launches \(X_j=Ae^{-gj},Y_j=Be^{-hj}\).
The launch separation is s gaps. With unknown comoving
distance d the two early absences and later arrivals give

\[
 X_0-Y_{k-1}<d\le X_s-Y_{s+k},\qquad
 Y_0-X_{k-1}<d\le Y_s-X_{s+k}.
\]

For a common period g, add the two inequalities. A and B
cancel, leaving

\[
 e^{sg}<\frac{1-e^{-kg}}{1-e^{-(k-1)g}}<\frac{k}{k-1}.
\]

The last comparison follows because successive increments
decrease. Thus even without a distance calibration or
synchronization the separation factor over 143 periods on
L2-6093 must be less than 20/19. The trial rate
\(\log(11/9)/13\) violates every bound in the table.

For different rates the first line implies
\(X_0-X_s<Y_{k-1}-Y_{s+k}\) and the reverse with X and Y
exchanged. The ratio of the later X span to the early X
span is at most \(e^{-(k-1)g}(s+1)/s\) by the same
decreasing increments argument. Multiplying the two
bounds gives

\[
 \frac{g+h}{2}<\frac{\log(1+1/s)}{k-1}.
\]

[`repeated`](Diamond.lean) proves the product implication
given the two span bounds. The [independent test](test_diamond_launch.py)
also constructs overlapping distance intervals for each
isolated pair with equal offsets and either a steady clock
or a period of 0.0001. Slow growth survives this particular
test. Neither reading has thereby reproduced the full order.
Allowing delivery waits, changing positions or varying
periods changes the problem.

## How much waiting would hide the trial growth?

Suppose receipt can follow the first reachable label by
an integer number of receiver gaps. Keep common rate
\(g=\log(11/9)/13\), fixed comoving positions and arbitrary
offsets. Let \(q=e^{-g}\). If every wait is at most W,
then neither direction can have reached the other by gap
\(k-1-W\) on the first launch. Both must have reached by
gap k on the second. Adding the two directions as before
requires

\[
 1-q^{k-1-W}<q^s(1-q^k).
\]

With the same wait W for every arrival replace k on the
right by \(k-W\). These conditions also suffice for the
four arrival labels in isolation. Set the two offsets
equal and choose a normalized distance strictly between
the displayed bounds. In the variable case either launch
can be delayed up to W to reach the recorded label.

| History | Smallest cap on variable waits | Smallest common fixed wait |
| --- | ---: | ---: |
| L2-6093 | 18 of 20 | 19 of 20 |
| L2-7093 | 12 of 18 | 17 of 18 |
| L2-8093 | 11 of 22 | 20 of 22 |
| L2-9093 | 6 of 20 | 17 of 20 |

The [reader](diamond_repeat.py) brackets q using rational
numbers whose thirteenth powers straddle 9/11. The
[test](test_diamond_launch.py) independently enumerates
pairs of waiting times and sums the travel budgets one gap
at a time. On L2-6093 the trial growth factor exceeds nine
during these 143 periods. At least one import would have
to wait 18 labels or more. A delay of one label cannot
explain the repeated lag. The comparison provides a
threshold for a new detector. The archives establish when
an import enters the journal. They do not independently
measure a waiting time after physical arrival.

## How fast can two comoving clocks run?

The next check needs no round surface, equal rates or common
clock offsets. Keep fixed comoving positions in one expanding
flat de Sitter chart. Suppose two early commitments are each
spacelike to the other home's middle commitment. Suppose both
middle commitments reach one later event. Write a,b for the
remaining conformal times early and u,v for those in the
middle, at the same two homes respectively. Their comoving
separation d satisfies

\[
 a-v<d,\qquad b-u<d,\qquad d\le u+v .
\]

The last bound follows by going through the common event.
Adding gives \(a+b<3(u+v)\). By
[`both_clocks`](Diamond.lean) at least one of the two
proper durations \(R\log(a/u),R\log(b/v)\) is below
\(R\log3\). All six station pairs qualify. At least three
of the four clocks must be that slow on the first 13 gaps.
A common constant rate would have to be below 0.08451 in
radius units per gap. The direct hand conversion gives 3.005.

**2a · Test variable rates on signs.** Use
[the calibrated analyser](CLOCK_FIT.md). The
[spacetime proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
uses a limiting current clock. Identifying the finite hand's
modular increments directly with that clock at scale R
would allow a slow home total phase at most
\((\log3)^2/(2\pi)\). Include complete reset to detection
spans at the origin in the specified interval, even when
the last comparison is recorded elsewhere. Take the
[sign score](DIAMONDS.md#how-to-test-a-whole-range-of-clocks)
with the entire allowance available at each detection.

Connect two homes if they qualify for the bound. Fast
homes must form an independent set. From the sum of
log scores remove the largest sum of positive scores
on any independent set. The [calculation](diamond_pairs.py)
uses a maximum weight clique in the complement with
each positive weight rounded up to a millionth of a nat.
The result bounds the sum on the true slow homes from
below, even if we cannot say which homes they are.
An [independent check](test_diamond_clock.py) covers
the graph by cliques and deducts one maximum per clique.
It still gives over 90 nats in the first window.

| [Signs](diamond_pairs.json) | Qualifying pairs per sphere | Signs at 1 to 14 | Lower log score, 1 to 14 | 14 to 27 | 27 to 40 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Station signs alone | 6 among stations | 45 | 0.72 | −0.34 | 0.21 |
| All origins | 17,440 | 2,951 | 112.81 | 3.09 | 3.85 |
| Either phase direction | 17,440 | 2,951 | 105.55 | 1.39 | 2.07 |
| Reaches by 11 and absences through 15 | 10,750 | 2,951 | 82.51 | −4.51 | −0.49 |
| Hands staying local | 17,440 | 102 | −4.92 | 0.24 | −0.13 |

The first window strongly challenges the joint reading.
The four stations alone and the local hands alone are
inconclusive. Including possible paths through ordered
contacts and shared loops leaves zero qualifying pairs
at this gap. The bound has no power there. These are
exploratory checks of overlapping evidence. In particular
the two clock arguments use many of the same signs.

**Open comparison.** Establish which absent imports bound
all usable signals, identify a proper period by independent
returns and check changing separations on that clock.
The records here neither force the direct hand conversion
nor rule out expansion under a different correspondence.
