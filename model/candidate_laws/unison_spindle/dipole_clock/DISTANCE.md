# Can the electric readings and the clocks share a radius?

**2a and 2b · Each of eight neutral histories disagrees with
two-way exchange at the slow field speed under the unit dipole
calibration.** This holds even if every station chooses its own
fixed location anywhere in a unit ball. A single directed window
per move is inconclusive. The [field samples](BANDS.md) admit
faster interpolations. No universal speed was measured.

## Which data can the observer use?

From the [delivered histories](README.md) take $D$ to be the
signed incidence with plus at the lower home, $J$ the successive
gains there and $Q$ the cumulative change of load per home.
Thus $Q_t=\sum_{a\le t}J_aD^\top$. Use the unit directions $U$
of the [angular detector](../../unison_loom/MOMENT_RANGE.md).
For a closing or the following opening average $o_t$, form the
three readings $Y_t=o_tD^\top U$. The
[central balance](../../unison_loom/BALANCE.md) gives
$E[Y_t]=Q_t U$ since the loop force has zero divergence.
The contrast between the two opening meters determines the
comparison. Given all contrasts and transactions, the average
and the closing have independent errors with variance three per
seam under the stated Gaussian law.

**Hypothesis.** The first moment of a unit source at $X_i$ inside
a unit ball is $X_i$. More generally the degree $\ell$ moment is
$r_i^\ell Y_\ell(\hat X_i)$. This is the regular harmonic response
from the [Poisson formula for a ball](https://axler.net/HFT.pdf).
Use common unit brightness, signed load change as source and
no additional changing dipole. Then $E[Y_t]=Q_t X$ up to a
constant background removed by centring. This is a proposed
electric dictionary. A surface law can give exactly the observed
response. The harmonic source here has a distinct role from the
transverse wave in the [interior comparison](INTERIOR.md).

## 1 · What happened to the charges?

Start with the final part of each neutral history with one double
and one vacancy at closing. There are 905 such labels. Subtracting
the final all-single load table leaves the exact signed difference
$S_t=e_i-e_j$. For each harmonic degree normalize the real basis to
unit norm per direction. Centre $S_tY_\ell(U)$ in time to obtain
weights $W_t$. For a common upper bound $r$ on the radii the mean
of the weighted sum cannot exceed
$2r^\ell\sum_t\|W_t\|$. This permits arbitrary motion. Sum the
actual readings and their projected noise variances. Invert using
one-sided 99% simultaneous bounds for six degrees on eight
histories and the pool.

| Degree | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| [Pooled lower bound on the maximum radius](radius.json) | 0.322 | 0.777 | 0.799 | 0.847 | 0.856 | 0.853 |

At least one contribution somewhere in the pool must reach that
far under the assumptions. The [reader](radius.py) reports the
two raw sums and their difference. The largest absolute pooled
deviation from unit surface response is 2.40 standard errors.

**What would exact means determine?** Let $x,y$ be the two
positions and $g>0$ a common brightness for this pair. Write
$M=g(x-y)=pz$ with unit $z$, midpoint $m$ and half distance $a$.
For the trace-free quadrupole $B=g\,\mathrm{STF}(xx^\top-yy^\top)$,

$$
v=Bz/p=m+z(m\cdot z)/3,\qquad m=v-z(v\cdot z)/4 .
$$

For the recorded tables the conditional means from the law give
$m\cdot z=0$. With $H_z(x)=(5(z\cdot x)^3-3(z\cdot x)|x|^2)/2$,
the cubic difference gives
$g(H_z(x)-H_z(y))/p=a^2-3|m|^2/2$. This fixes $a$ and then
$g=p/(2a)$. [The inversion](pair.py) recovers the two detector
directions themselves at all 905 labels, to numerical error below
$5\times10^{-15}$. These are conditional expectations derived
from the sharp words. An individual noisy reading lacks this precision.
Free degree gains can absorb a common radius rescaling by
$\lambda^{-\ell}$.

[The tables](pairs.json) contain positive three-dimensional Gram
minors and 92 returns to the same station in two writes.
On L2-721226 the vacancy closes at 152, 216 and 152 at labels
198, 199 and 200. Ball arithmetic gives a chord greater than
0.260789. If the same localized cause visits these positions with
a common projected speed bound, the two periods on 152 alone
require speed above 0.260789. [Lean](Wall.lean) checks the
time inequality and moment identities. The chart has rank three
even when all the points lie on a surface. The
[OPH chart theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L985)
and its [Lean hypotheses](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean)
distinguish the chart from an independently measured radial dimension.

## Test the earlier meters without using their outcomes for placement

The [initial comparison](result.json) on the eight archived
replicas took the uncentred score over the whole interval.
The measured 50,694.96 ± 857.50 falls close to the unit prediction
50,584.91. The local upper bound charging all contacts is
50,621.88. This test is inconclusive. The blank opening gives
0.50 standard errors. The noise ratio from paired differences is
1.0011. The [ordered follow-up](paths.json) gives a discrepancy
of 13.64 standard errors for swaps after centring. Keep this
exploratory choice separate from the neutral test.

Use the [reserved 812 labels](early.json) strictly before the
last pair. The two sets of meters are disjoint. Use the earlier
comparisons to fix $W$ as the time-centred $QU$ rounded to
millionths and corrected to exactly zero sum. Both independent
readings have variance $3\|WU^\top D\|_F^2$ for the statistic
$\sum_t W_t\cdot Y_t$. The scores are 13,619.36 and 12,386.10
with standard errors 438.84 each. Their difference is 1.99
standard errors. The average is 13,002.73 ± 310.31. The surface
prediction is 13,248.63.

At speed 0.12025, rounded **up** from the slow interpolation, the
[early tests](early.py) give the following limits. Use 3.37404
standard errors for 27 simultaneous one-sided comparisons at 99%.
The last line is a separate exploratory follow-up.

| Timing premise | Pooled mean ceiling | Excess in standard errors | Required speed at unit gain | Required gain at fixed speed |
|---|---:|---:|---:|---:|
| Serial swaps at each home | 7,054.97 | 19.17 | ≥0.2040 | ≥1.694 |
| Both partners ready, in slot order | 5,986.86 | 22.61 | ≥0.2405 | ≥1.996 |
| One directed window per transfer | 13,560.71 | −1.80 | ≥0.1045 | ≥0.881 |
| [Consecutive directed moves](directed.json) | 7,486.17 | 17.78 | ≥0.1929 | ≥1.597 |

Each history separately exceeds the first two ceilings by at least
3.50 and 4.43 standard errors respectively. A two-way swap charges
one distance in parallel and uses time at both homes. The first
test needs only each home's local duration budget. The others
allow stationary offsets at equal rates. The [ordered test](paths.py)
requires each partner's previous appointment to finish first even
if the preceding flight costs zero. For the [directed follow-up](directed.py)
follow each discrepancy within a write until two discrepancies
meet. Different placements are allowed on every sphere. The
bounds use the full sequence of choices, including late ones.
Failure to exclude a placement does not prove one exists.

### Check the upper certificates

Put $A=Q^\top W$. Assign each edge an arbitrary vector $F_e$.
For every allowed path $p$ choose a nonnegative price $c_p$.
A path from $i$ to $j$ has total chord length at most
$v+o_j-o_i$ in units with epoch offsets $o$ scaled by speed.
An individual home budget has zero offset. Let $d_i$ be the
net incoming price. Then the Euclidean inner product obeys

$$
\langle A,X\rangle\le
\sum_i\|(A-DF)_i\|+
2\sum_e\left(\|F_e\|-\sum_{p\ni e}c_p\right)_+
+v\sum_p c_p+2nL\sum_i |d_i|.
$$

Expand the inner product, use unit station radii and bound
uncovered chords by two. For the final term any feasible offset
system has a representative of magnitude at most $2nL$, with
$n$ homes and at most $L$ edges per path. Take shortest paths
from a zero-cost artificial root in the reversed offset graph.
Feasibility rules out negative cycles and each edge costs at
least $-2L$.

The [solver](flight.py) suggests vectors and prices with a
26-direction relaxation. The checker uses integers, rounding
each square root upwards. Its validity does not depend on
optimizer convergence. The [archived comparison](read.py)
also constructs a fast schedule at 16 times the tested speed.
