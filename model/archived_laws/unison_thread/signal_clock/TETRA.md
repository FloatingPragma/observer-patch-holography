# Four stations and one early arrival

**1 · 2a · 2b. Eight of nine prospective timings agree.** Launching
at seam 328 changes the closing at seam 4 on label **15**, one before
the prediction. Later transfers during repair explain the advance.
The four-station table admits an approximate Euclidean tetrahedron.
Inferring physical depth requires an independent travel rule,
regularity bound and timing calibration.

[Plan](TETRA_PLAN.md) · [Settlements](tetra_view/manifest.json)
· [Measured contrasts, timing and witnesses](tetra.json)
· [Reader](tetra.py) · [Independent checks](test_tetra.py)

## The comparisons on L3-1663001

Reverse one offer pair on the ordinary opening. [Run](tetra_run.py)
each preparation to settlement with the pinned Collider and replay
under the second legal service order. Homes 0 and 1279 verify matching
active histories at their respective seals. There are 183 strict
repairs per run. Each active write advances its origin's reference by
$\pi/(6\log 3)$. The differences below compare **matched laboratory
histories**. One observer does not possess both alternatives on a
single tape.

| Launch seam and write | Only changed transfer then | Final write | Seal at 0 | Seal at 1279 |
|---|---:|---:|---:|---:|
| 328 on 2 | −1 | 962 | 1,010 | 1,006 |
| 529 on 3 | +1 | 970 | 1,018 | 1,014 |
| 1914 on 2 | +1 | 657 | 705 | 701 |

Each transfer difference is the new arm minus the ordinary arm,
oriented to the lower home. The ordinary history ends at 443, giving
443 common labels per pair. The signal here is the first nonzero
**central closing contrast**. The following columns give a prediction,
a conditional ideal result, the first numerically unequal label and
the first labels exceeding each absolute threshold in closing units.

| Launch → receive | Predicted | Proved | Unequal | $10^{-12}$ | $10^{-7}$ | $10^{-5}$ |
|---|---:|---:|---:|---:|---:|---:|
| 328 → 4 | 16 | **15** | 15 | 15 | 19 | 22 |
| 328 → 529 | 16 | 16 | 16 | 19 | 25 | 32 |
| 328 → 1914 | 16 | 16 | 16 | 18 | 25 | 32 |
| 529 → 4 | 17 | 17 | 17 | 17 | 24 | 29 |
| 529 → 328 | 17 | 17 | 17 | 17 | 25 | 29 |
| 529 → 1914 | 17 | 17 | 17 | 21 | 29 | 35 |
| 1914 → 4 | 16 | 16 | 16 | 17 | 23 | 31 |
| 1914 → 328 | 16 | 16 | 16 | 19 | 27 | 33 |
| 1914 → 529 | 16 | 16 | 16 | 20 | 26 | 34 |

The three reverse observations from seam 4 were known before the plan.
Its setting on 174 gave 188 at all three receivers. The new initial
closing differences at the remote seams range in absolute value
from about $9\cdot10^{-16}$ to $3.2\cdot10^{-10}$. A fresh closing
measurement has standard deviation $\sqrt3$. The common error cancels
in the paired contrast. No detector here resolves these times on an
individual history.

## The failure traces to measured transfers

The first changed gain on 328 is on write 2. On write 3 home 486
visits 325 **before** 1377 in the new arm, reversing the ordinary
order. Home 487 then visits 1386 after 1377, and 485 visits 805
after 1386. Transfer differences along 325, 1377, 1386, 805 are
$-1,+1,-1,+1$ on that same write.

| Changed seam | Label | Transfer difference | Ring steps to 4 | Earliest allowed closing |
|---|---:|---:|---:|---:|
| 328 | 2 | −1 | 14 | 16 |
| 805 | 3 | +1 | 12 | 15 |
| 1386 | 3 | −1 | 12 | 15 |
| 1385 | 4 | −1 | 11 | 15 |
| 1387 | 4 | +1 | 11 | 15 |

The bound counts four ties. The paired closings give one combined
contrast of
$-3.1683\cdot10^{-10}$ at 4 on 15. Removing the later transfers
from the timing calculation restores the failed estimate. That
removal is a diagnostic calculation only.

For the [conditional timing proof](FRONT.md), include every recorded
transfer change. At each receiving seam minimize launch label plus
ring distance over all changed transfers, including later ones. No
earlier effect is possible in the closing update. To exclude exact
cancellation at that minimum, evaluate the analytic extension at
identity first rotations using 640-bit Arb intervals. Each interval
excludes zero. Thus the stated first change occurs almost surely
given the corresponding pair of integer gain prefixes in the ideal
matched law.

[Strict priority inequalities](FEASIBLE.md) also verify positive mass
for each prefix separately. Identity rotations permit the measured
orders through 17 for 529 and through 16 for 1914. For 328 identity
fails at write 10. Two priority rows give opposite left sides and
right sides summing to less than −0.143. A first rotation of 4 radians
on seam 1387, identity elsewhere, works through 16 allowing exchanges
between zero transfers. This witness was chosen after the result.
Both the feasibility angles and the analytic test point belong to
the proof. The experimental contrasts come from the full settlements.

**Additional retrospective check.** Among all seams with a bound
through the last target label in each arm, the same proof succeeds
on 1,375 for 328, 1,330 for 529 and 1,392 for 1914. Of the 4,097
bounds, 4,090 already show inequality at that label in floating point.
Later transfers advance 411 bounds for 328 and none for the other two
in these windows. These are overlapping checks of three histories.
The [surface construction](SURFACE.md) still approximates the
first-response calculation if the later measured transfers enter as
timed sources. That model needs the transfer history to predict these
advances.

## What the clocks permit

The 12 directed delays including the known arm are 14 except 328 → 4
which is 13. A static reciprocal model with fixed offsets predicts
$D_{ij}=d_{ij}+h_i-h_j$. Summing around the triangle 4, 328, 529
in opposite directions gives identical sums for that model and a
difference of one in the data. Hence **at least one directed error
is at least $1/6$ tick**. This is attainable on the table. Take
the six opposite-direction means as distances, 13.5 on 4–328 and
14 elsewhere. In station order 4, 328, 529, 1914 take offsets
$(1/6,-1/6,0,0)$. This is a retrospective fit of the directed table.

The [planned control](SURFACE.md#a-finite-test-with-a-regularity-bound)
requires true distances in $[13,15]$. A total uncertainty of at most
half a tick on each observed mean keeps that condition. **No such
physical uncertainty was established.** Earlier arrival through changing
appointments, detector latency, clock rates and differences in how
signals are produced and received must enter any calibration.

### Can different constant clock rates give an exact fit?

No. Write $A,B,C,D$ for seams 4, 328, 529, 1914 and $X_n$ for
the proposed time of label $n$ at station $X$. Use strictly increasing
clocks, fixed across these preparations. Suppose the first changes
are **exact** arrival times with stationary reciprocal travel and no
extra delay. For a pair, subtract the departure time from the arrival
time in each direction and equate the two durations. The launches
at $B,D$ both occur at local label 2. Their mutual arrivals are on 16.
Station $C$ launches on 3 and receives from both on 16. Hence

$$
B_2+B_{16}=D_2+D_{16},\qquad
B_2+B_{17}=C_3+C_{16}=D_2+D_{17}.
$$

The old launch at $A$ on 174 reaches both on 188, while their
returns to $A$ arrive on 15 and 16 respectively. Thus

$$
B_2+B_{188}=A_{174}+A_{15},\qquad
D_2+D_{188}=A_{174}+A_{16}.
$$

Subtracting the first equality gives the required clock comparison

$$
D_{17}-D_{16}=B_{17}-B_{16},\qquad
(D_{188}-D_{16})-(B_{188}-B_{16})=A_{16}-A_{15}>0.
$$

Any two affine clocks with equal increments over 16–17 also have
equal increments over 16–188. Even independent constant rates and
offsets fail. The equation predicts a relative drift **if** one
maintains the exact flight interpretation. The experiments did
not independently measure such a drift.

One small change suffices. Set all times equal to the label, except
that $B$ advances by $170/171$ per label after 17. Then $B_{188}=187$,
the $AB$ duration is 13 and each other duration is 14. These distances
admit a Euclidean tetrahedron by the planned control.

With unrestricted increasing clocks even a **flat plane** fits all
twelve directed readings exactly. The following is a constructed
control. Interpolate the listed times linearly between labels.

| Station | Position | Labels | Times |
|---|---|---|---|
| A | $(0,7)$ | 15, 16, 17, 174 | 7, 25, 30, 40 |
| B | $(0,0)$ | 2, 16, 17, 188 | 0, 24, 25, 47 |
| C | $(12,-9)$ | 3, 16, 188 | 10, 15, 60 |
| D | $(24,0)$ | 2, 16, 17, 188 | 0, 24, 25, 65 |

The [clock checks](test_tetra.py) verify each direction against the
original launch and arrival labels. These alternatives show why
the depth test needs a separate timing calibration.

### Additional sensitivity check with one tick per mean

This extension was derived after the early arrival. Allow 4–328 in
$[12.5,14.5]$ and the other five pairs in $[13,15]$.

* **Euclidean depth.** The [same centered Gram argument](SURFACE.md#a-finite-test-with-a-regularity-bound)
  using squared distances in $[12.5^2,15^2]$ gives three positive
  eigenvalues at least $175/4$. The distance from each vertex to
  the plane of the others is at least $\sqrt{175/3}$, about 7.64
  in units of distance traveled per tick. Indeed the difference from
  that vertex to any affine combination of the others uses a centered
  coefficient vector of squared norm at least $1+1/3$.
* **Regular surface exclusion.** Keep the same convex normal disk and
  $|K|R^2\le9/16$ as in the plan. Sharpen the upper polar distortion
  to $549/500$ using
  $\sinh(x)/x\le1+(x^2/6)/(1-x^2/20)$ for $0\le x\le3/4$,
  by bounding the tail after $x^2/6$. Multiply Euclidean coordinates
  by $29/32$. All distances are then at most 15 and at least
  $b=13r$ except one allowed down to $a=12.5r$, where
  $r=(29/32)/(549/500)$.
  Every triangle angle has cosine at least
  $c_1=1-225/(2ab)$ by the cosine law. If both adjacent sides
  are ordinary, use $c_2=1-225/(2b^2)$. Now $c_1>-1/2$
  and $c_1+c_2>0$. This excludes collinear triples and a point
  inside a triangle. In a convex quadrilateral at most two angles
  use the short side. Their total with the other two is at most
  $2(\arccos c_1+\arccos c_2)<2\pi$, also impossible.

The resulting depth is a prediction of a calibrated Euclidean reading
only. A curved surface outside the stated regularity domain remains
possible. No volume growth, free particle motion or gravitational
source is measured by this table.

### A sharp rate requirement from the readings

This additional calculation uses the same twelve entries. Suppose
the fastest and slowest increments of the four clock maps have
ratio $R$. Normalize the smallest increment to one. The relative
drift after label 17 must be at least one, so
$171(R-1)\ge1$. The **minimum possible ratio is exactly 172/171**.
An attaining choice, in the order of the stations above, is

$$
 A_n=n+1/2,\quad B_n=n,\quad
 C_n=n+(n-16)_+/172,\quad D_n=n+(n-17)_+/171.
$$

Here $x_+=\max(x,0)$. Direct substitution gives $AB=13.5$,
$AC=AD=14.5$ and all other durations 14. The bound is on maps to
a common travel clock, conditional on exact reciprocal flight.
A variable instrument delay could have the same effect.

There is also a useful sufficient calibration target. Assume
each increment lies in $[1,1.01]$, and each directed duration
differs from a fixed reciprocal distance by at most $1/16$.
These are proposed independent bounds. Add opposite durations
and divide by two. The station offsets cancel. If $i,j$ launch
on labels $l_i,l_j$ with recorded delays $d_{ij},d_{ji}$, the
two signed spans on the individual clocks are

$$
 a=l_j+d_{ji}-l_i,\qquad b=l_i+d_{ij}-l_j.
$$

Bound each span $s$ between $s+0.01\min(0,s)$ and
$s+0.01\max(0,s)$. Average, then enlarge each end by $1/16$.
[Exact arithmetic](test_tetra.py) gives a subset of the expanded
intervals above for every pair. Under those calibrations the same
Euclidean depth and regular surface conclusions follow. This test
allows the clocks to run at variable rates. The [two-station calibration](DRIFT.md)
bounds one difference of elapsed intervals under a transfer
assumption. Individual increments and travel errors remain open. The [first responses](FRONT.md)
are ideal differences between preparations and can precede
detection by many ticks.

[Clock sensitivity](RATE.md) · [Exactly indistinguishable rates
on one history](RETIME.md) · [Direct station comparison](STATION.md)
· [Two clocks on the same sphere](DRIFT.md)

## Replay with existing packets

From the repository root with NumPy, SciPy, python-flint and pytest,

```sh
python -m model.candidate_laws.unison_thread.signal_clock.tetra
python -m pytest -q model/candidate_laws/unison_thread/signal_clock/{test_surface,test_tetra}.py
```
