# How much growth can two timing comparisons admit?

**From observer 0's count 4000 to 10000 the scale factor could grow by
less than .05064%** under the comoving interpretation below. Two timing
comparisons suffice. The bound requires no exponential law or distant clock
calibration. A [separate bearing comparison](expansion.md) already rejects
using this interpretation for *all* dependencies and misses.

[A separate Level 3 comparison](comoving_marks.md) uses deliberately sent marks to bound growth without calibrating the distant clock.

[Inputs](../slice202/ranges.json) · [Exact thresholds](scale_window.json) ·
[Calculation](scale_window.py) · [Checks](test_scale_window.py)

## Four records of one observer and two of another

Use the [seven histories](../slice202/ranges.md) of the protected Level 202
v4 primary, radius 13,952, release `20261203-electric-seams-v1`, seed
2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
C is observer 0 at offset 1597151118. A is 1565594273, called B in the
[earlier analysis](expansion.md#the-observations). Each counts from its own
home. The [receipt-shell implication](../../../../../Lean/Geometry/ObserverReceiptShells.lean)
and the reciprocal threshold 3728 give two comparisons.

* A(3727) is incomparable with both C(0) and C(7454).
* C(6496) precedes A(10224), which precedes C(13952).

Assume fixed comoving positions with shortest comoving distance d, unit
conformal signal speed, and a continuous positive nondecreasing scale factor
a. Take equal proper intervals at C as the unit. Use the two absences in
the first comparison as exact optical misses with no processing delay.
The second comparison needs only causal access. Positive dependencies
do not by themselves establish that either station sent newly timed light.

## Eliminate the unknown distance

Let t be proper time at C from its home and f(t)=1/a(t). A conformal
interval is the integral of f. Two events at C both incomparable with
one event at A must be separated by less than 2d. The other pair spans at
least 2d. Therefore

    ∫[0,7454] f < 2d ≤ ∫[6496,13952] f.

Cancel the overlap and reserve the last two intervals. Since f is
nonincreasing,

    ∫[0,6496] f − ∫[7454,13950] f < 2 f(13950).

For any 0 < j < k < 13950 put q=min(j,6496,13950−k). Pair the first q
units on the left with the last q on the right. Their difference is at
least q[f(j)−f(k)]. The remaining equal lengths contribute a nonnegative
difference. Using f(13950)≤f(k) gives

    a(k)/a(j) − 1 < 2/q.

This gives 1/1975 for [4000,10000] and 1/3248 for [6496,7454].
The bound is sharp for these two brackets alone. A unit downward step
of f at t in [j,k] contributes min(t,6496,13950−t) to the difference
of integrals. Choose a location attaining q. A step from 1+δ to 1
therefore works for any 0<δ<2/q. Replace it by a sufficiently narrow
continuous ramp inside the window. Choose 2d strictly between the
two original integrals and place each A event at the midpoint of its
respective conformal interval. These midpoints are ordered. This supplies
only the two required timing comparisons.

**Control.** Set f=1+δ to count 9999, interpolate linearly to 1 at
10000 and keep it there. Growth of .050% admits a distance. At .051%
the first conformal interval already exceeds the second. Neither curve
is an estimate of the actual expansion.

## One further check that needs no expansion law

For the [supplied collinear placement](../row_27/service_time.md#a-gate-that-works-then-fails-to-transfer)
put N₂ (1597151119) between C and A on a straight comoving segment in
spatially flat FLRW. For this check alone, assume all three stations have
the **same increasing count-to-conformal-time mapping**, including epoch,
and read first optical arrivals without waiting. Home 1510014976 reaches
A at 7395 and C at 9279, so its distance to A is strictly smaller. At
fraction u along the segment the distance is at most the convex combination
of those two distances, hence shorter than at C. N₂ must see the report by
9279. It first sees it at **9280**. No change to a common time mapping
repairs that ordering. A [different three-dimensional placement](../slice202/ranges_space.md)
matches all seven counts on this report.

These tests constrain specific reconstructions. They provide no independent
proper durations, late horizon identification or value of Λ. The
[area comparison](census.md) would still require a survey on the same
identified physical region.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
python -B -m "$p.scale_window"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_scale_window"
~~~
