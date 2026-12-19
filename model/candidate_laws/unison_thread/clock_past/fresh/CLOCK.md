# What two real clocks rule out

**2a · 2b.** This is a retrospective test on the [fresh settlement](README.md).
Receiver 0 and receiver 1279 agree on four positive contact paths
and two absent comparisons. If the reference ticks measure a common
proper unit and the metric satisfies the assumptions below, **at
least one of those absent comparisons must be possible in the
metric**. Both absences are between actual sharp hand readings.
The result uses no fitted positions and works in any spatial dimension.

[Six comparisons](four.json) · [Bracket reader](ticks.py)
· [Independent sweep](test_sweep.py) · [Finite proof](Four.lean)
· [Segment bounds](Ticks.lean)

## What the clock interpretation assumes

Let A be 0 and B be 1279. Denote A's active close at local
write $i$ by $A_i$. Assume one causally convex chart with
$g=F^{-2}(-dt^2+d\mathbf x^2)$. A is a geodesic along
$\mathbf x=0$, continuously calibrated by $F(t,0)=1$.
Choose the offset $t(A_i)=i$. Each interval on B is one
proper tick in the same units. B can accelerate. Assume
the metric admits all observed contact paths.

For the tested diamond assume $F\ge1$ along the traveller.
Flat space satisfies this. [Null convergence and the calibrated
geodesic](../CURVATURE.md#a-stronger-test-using-the-eight-transfers)
imply it if the corresponding straight null segments are present.
Along such a ray $\mathrm{Ric}(N,N)=2F''/F\ge0$ and the initial
slope is zero. Proper time on a curve is therefore bounded by
its flat proper time. This calibration of the central geodesic
is stronger than observing a sequence of modular tick labels.
No spherical symmetry of B's trajectory is assumed.

Write $u=t-r$, $v=t+r$, $r=|\mathbf x|$. A link from $A_i$ to
$B_j$ requires $i\le u_j$. The reverse direction requires
$v_j\le i$. The interval between any two B events satisfies

$$
 (\Delta\tau)^2\le\Delta t^2-|\Delta\mathbf x|^2
 \le\Delta t^2-(\Delta r)^2=\Delta u\,\Delta v.
$$

The first inequality uses the flat straight-line maximum and
$F\ge1$. Both optical differences are nonnegative. [Lean](Ticks.lean)
checks the finite segment argument and the combination of segments.
The smooth version follows by integration or the same
Cauchy–Schwarz bound. The metric assumptions remain explicit inputs.

## Two absences are enough

[The reader](four.py) starts from the reciprocal appointments in
the two matched deliveries. The four positive paths require

| Recorded path | Implication |
|---|---|
| $A_6\to B_{15}$ | $u_{15}\ge6$ |
| $A_8\to B_{16}$ | $u_{16}\ge8$ |
| $B_{109}\to A_{119}$ | $v_{109}\le119$ |
| $B_{110}\to A_{121}$ | $v_{110}\le121$ |

There is no path either way between $B_{15}$ and $A_{25}$,
or between $A_{101}$ and $B_{110}$. All four endpoints
recorded a minus sign. Only the occurrence of the reading
matters here. Interpreting both absences as spacelike gives
$v_{15}>25$ and $u_{110}<101$.

For a one-tick leg put $x=\Delta u$ and $y=\Delta v$.
Then $xy\ge1$ gives $x+4y\ge4$ and $4x+y\ge4$.
Apply the first inequality on 15–16 and the second on 109–110.
The four positive paths give

$$
 u_{16}+v_{16}\ge v_{15}+8.5,\qquad
 u_{109}+v_{109}\le u_{110}+118.5 .
$$

If both absences were spacelike, $t_{16}>16.75$ and
$t_{109}<109.75$. That leaves **less than 93** units of
coordinate time for 93 units of proper duration.
Equivalently the positive paths and clock bounds require
$u_{110}-v_{15}\ge76$, hence $B_{15}$ can reach $A_{25}$
or $A_{101}$ can reach $B_{110}$ in the metric.
[The checked implication](Four.lean) is a disjunction.
The [unit-clock fit](unit-six.json) adds both. Its many other
additional pairs have no such proof.

## If every missing contact comparison is spacelike

For $B_j$ let $p_j$ be the last reaching A close and $f_j$ the
first reached A close. When the endpoints are present, this
stronger hypothesis implies
$p_j\le u_j<p_j+1$ and $f_j-1<v_j\le f_j$.
Thus for $i<j$ the squared duration is strictly below
$(p_j+1-p_i)(f_j-f_i+1)$. A tie already excludes the nominal
duration. Use only complete outer brackets.

| Axis | Traveller endpoints | First bracket | Last bracket | Required duration | Strict upper bound |
|---|---|---|---|---:|---:|
| 0 | 1279 at 67 and 69 | 58, 79 | 58, 79 | 2 | 1 |
| 0 | 1279 at 18 and 32, both − | 10, 30 | 21, 42 | 14 | $\sqrt{156}$ |
| 1279 | 0 at 26 and 29 | 16, 36 | 17, 37 | 3 | 2 |
| 1279 | 0 at 180 and 319, both − | 171, 189 | 308, 328 | 139 | $\sqrt{19320}$ |

Swapping axes here is a separate clock hypothesis.
For the first row, 67 and 69 are ordinary closes. The intervening
68 has a negative sign. Even allowing each A bracket width to
be at most $1+\delta$ and each B tick at least $1-\delta$
would require $2(1-\delta)<1+\delta$, or $\delta>1/3$.
In the signed rows only the two traveller endpoints need signs.
These bounds use additional absences beyond the two in the
previous proof.

[All windows](ticks.json) are obtained by following both clocks
through the full slot graph. A second sweep verifies all 886
brackets. With A as axis 1,729 of 89,253 bracketed pairs give
a smaller squared upper bound and 1,915 tie. With B as axis
3,418 of 89,676 give a smaller bound and 3,630 tie. These
comparisons overlap. They are exact tests of a dictionary,
not independent measurements of a physical time deficit.

The four-close proof was found by relaxing the missing links,
looking for inequalities that remain binding and checking
the resulting six comparisons directly. No optimizer failure
is used as evidence. A nonuniform relation between conformal
and proper time, a different metric, an accelerated central
clock or a missing signal that could have propagated are
still possible. This is not an exclusion of the repair law.
