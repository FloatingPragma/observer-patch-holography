# Two ordinary movements test a common signal speed

**On two unconditioned L0 spheres, the sole double moved from home
4 to 14 in one write and from 14 to 4 in one write, respectively.**
These are opposite patches. Even with completely unknown clock
offsets, one stationary calibration of the two homes cannot fit
both movements and the earlier radar bins if the signal law below
applies. This uses no estimate of a travelling hand's elapsed rotation.

[Reader](flow.py) · [Paths, receipts and bounds](flow.json) ·
[Independent checks](test_flow.py) · [Radar calibration](../watch/PATCH.md)

## 1 · What moved?

This is a retrospective check on the [first](../strings/random_receipts.json)
and [second](../strings/validation_receipts.json) panels of ordinary
[Relay](../law.py) settlements. The [acquisition](../strings/random_runs.py)
used random loads, ballots and ordinary inputs throughout. The
reader checks the active commitments and all twenty deliveries on
each of the 192 histories, including early stops. From one close
to the next there were 229 changes of home with exactly one double
at both ends. These two were the only ones between opposite patches.

| Archive key | Closes | Last local codes | Transfers of the double | First read of its original hand |
|---|---|---|---|---|
| 202612260 | 3 to 4 | 52 at 4, 70 at 14 | 4 → 3 → 8 → 18 → 13 → 14 | From 2, read − at 13 on write 5 |
| 202612330 | 1 to 2 | 52 at 14, 52 at 4 | 14 → 19 → 5 → 15 → 6 → 16 → 7 → 4 | From 10, read − at 9 on write 7 |

A balanced split cannot create a double from two loads at most
one. A single and a double leave exactly one double. A vacancy and
a double leave none. Thus the sole double at both ends survives the
intervening contacts and is uniquely matched. The [hand rule](../watch/PHASE.md)
moves the same distinction on each transfer. An independent walk
follows local slots from the opening, checking that the hand reaches
its first detector only later. Neither sign enters the distance
inequality. These records give two motions in different experiments.
They do not constitute a return of one particle.

## 2a · What the observers can compare

Homes 4 and 14 each use their active record with reference step
$\pi/(6\ln3)$. Code 52 records arrival of the double and 70
records retention. Each home can read that code immediately on
commitment. Identifying a unique double uses the later comparison
of the delivered records. All observers 0 through 19 can do that
on each sphere.

The [earlier bearing histories](../exchange/bearing_receipts.json)
are a separate calibration. Opposite pulse preparations there use
matched meter errors. The [reader](../watch/patch.py) verifies both
directions of a three-period response bin at angle $\beta=144°$
and a one-period bin at $\gamma=60°$ to thresholds $10^{-10}$,
$10^{-8}$ and $10^{-6}$. Use the projected edge midpoints in the
[measured angular chart](../exchange/chart.json) for this calibration.
The hypotheses are common wall rates, fixed station offsets within
the reciprocal tests, and first visibility in the bin containing
the fastest travel time $D$ plus common latency. Averaging the
two directions cancels the offsets. Subtracting the two bins gives

$$
 D(\beta)-D(\gamma)>1 .
$$

The latency can include a launch advance. Detector silence by
itself cannot establish the premise about fastest travel.

## 2b · Can the released motions share the radar geometry?

Assume the same isotropic optical distance bounds both motions,
and each close localizes the double somewhere in the closed home
triangle. Take $D$ nondecreasing with the triangle inequality.
Represent local close $n$ at home $j$ by $n+b_j$ in wall periods.
Allow any time origin for each history, but require the **relative**
offset $b_{14}-b_4$ to transfer between them. These are physical
hypotheses about a proposed effective description.

All nine corner dot products across 4 and 14 are at most
$-1/\sqrt5$ on the round chart. Convex combinations preserve this
upper bound. Normalizing the rays can only make it more negative.
Thus each motion spans at least $\alpha=116.5650\ldots°$ even
if the positions within the patches change on every visit. The
reader allows $10^{-12}$ error on each measured Gram entry here
and in the radar angles. It gives $\alpha>\beta-\gamma$ by more
than 32 degrees. On a great circle the triangle inequality implies

$$
 D(\alpha)\ge D(\beta-\gamma)\ge D(\beta)-D(\gamma)>1 .
$$

The respective time budgets are $1+b_{14}-b_4$ and
$1+b_4-b_{14}$. Their sum is exactly two. Hence no such offsets
work. The conclusion needs neither concavity nor synchronized
clocks. It allows forced motion, arbitrary waits and arbitrary
lapse profiles consistent with the assumed optical distances.

**Size of the conflict.** If $D$ is also concave with $D(0)=0$,
as on the [optical caps](../radar/OPTICAL.md), the mean slope up
to $\alpha$ is at least the slope from $\gamma$ to $\beta$.
Thus $2D(\alpha)>2\alpha/(\beta-\gamma)>2.7753$ periods. The
same calculation with prompt visibility gives more than 3.2379.
The concave common-latency comparison would need the relative
offset in the first history to exceed that in the second by over
0.7753 periods. With fixed offsets, the extra effective latency
at the larger radar angle would have to exceed 0.2793 periods.

**Alternatives.** At 71 degrees per period with prompt visibility,
a change in relative offset from +0.65 to −0.65 permits these two
motions separately if each uses a closest corner pair. An angular
speed of 200 degrees per period with respective latencies 0.3 and
1.4 at 60 and 144 degrees also reproduces the two bins and allows
both motions at zero offset. These controls concern just the
specified comparisons. Varying clock rates, different positions
for the tracked excitation or delayed electric response remain open.
The [one-clock reply](../local_reply/README.md) avoids relative
offset transfer but uses prepared controls. The present comparison
avoids those controls on the moving loads.

## A second test after release of the two transmitters

[Mail archive](../belt/mail_receipts.json) · [Interval archive](../belt/interval_receipts.json)
· [Release protocol](../watch/MEETING.md)

The other two panels have 48 complete settlements each. They hold
two transmitters through write 164, then leave the offers free.
There are 1,246 changes of address after that close with a unique
vacancy or a unique double of the indicated kind at both ends.
Here is an independent obstruction on seven of these changes. It
needs one **fixed** position in each home patch across both load
types and all preparations, and uses the concavity assumption.
It does not require a trip across opposite patches.

| From → to | Archive key | Starting close | Load | Weight | Direction coefficients |
|---|---:|---:|---|---:|---|
| 1 → 11 | 94 | 165 | Vacancy | 1 | 1, 1, 0 |
| 11 → 9 | 97 | 164 | Double | 1 | −3, −5, 4 |
| 9 → 4 | 107 | 173 | Double | 2 | −4, 7, −3 |
| 4 → 10 | 100 | 174 | Double | 2 | 7, 0, −3 |
| 10 → 17 | 72 | 172 | Double | 1 | −6, 5, 5 |
| 17 → 1 | 119 | 168 | Double | 1 | 0, −1, −1 |
| 10 → 9 | 95 | 165 | Double | 1 | −1, −1, 1 |

The weights add the directed cycles 1 → 11 → 9 → 4 → 10 → 17 → 1
and 10 → 9 → 4 → 10. Every station has equal incoming and outgoing
weight. Summing $1+b_j-b_i$ cancels all offsets and gives nine
periods. Counting a leg twice in this inequality gives it no
additional statistical weight.

Let $x_i$ be the unit direction of home $i$. For each directed leg
normalize the indicated combination of the measured unit corner
vectors 0, 1 and 5 to obtain $u_{ij}$. The chord length dominates
$u_{ij}\cdot(x_i-x_j)$. Sum these projections with the table weights.
At each home the coefficient of $x_i$ is a single vector.
Its least dot product with the three corners is positive at every
home, so the same lower bound holds for all normalized convex
combinations. The six minima sum to more than $9(1.35)$.
The weights and directions were found by searching for a balanced
set of inequalities with a large lower bound. The certificate
depends only on the displayed integers and the archived readings.

For chord $d$ the angle in radians is $2\arcsin(d/2)$. The tangent
at $d=1.35$ lies below this convex function. Even at $d=2$ the
tangent reaches less than 136°, so it bounds the angle capped at
$\beta$ too. The [interval calculation](flow.json) gives weighted
mean capped angle greater than 84.9089°. Concavity of $D$ therefore
requires **more than 1.0108 periods per leg** on average, above
the available one. Allowing a different position for each use of
each home removes this argument. Each of the seven pairs separately
has corners less than 64° apart.

Both results exclude timing and localization assumptions on measured
histories. They neither identify physical light speed nor measure
a source for gravity. A next comparison would determine whether
the same wall calibration transfers between the random preparations,
using an independent signal and the local records of 4 and 14.
