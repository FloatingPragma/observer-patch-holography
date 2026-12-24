# Could each observer infer a growing volume?

**2b · Conditional differences.** The principal radial profiles
give increases in the volume at given area for 1,549 out of
8,960 individual station histories. A wave missed by the
instrument can reverse the comparison for the whole ball.
Even a positive comparison concerns a volume relative to a
flat ball of equal area. The area history of a moving group of
bodies is unknown.

## A finite-radius calculation

Consider a round comparison ball of radius $R$ about a specified
observer in its leading rest frame. Let $V,A$ be its proper
volume and area. Define

$$
D_R=\left.\frac{d}{dg}\left(V-\frac{A^{3/2}}{6\sqrt{\pi}}\right)\right|_0
=V'-\frac R2 A'=\frac14\int_B(R^2-r^2)T_{00}\,d^3x.
$$

Here $r$ is distance from that observer in the flat reference.
This is the [OPH finite-radius constraint](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2603)
in flat background, also related to the
[first law of causal diamonds](https://arxiv.org/abs/1812.01596).
For a check, integrate
$\partial_i\partial_jp_{ij}-\Delta\mathrm{tr}\,p=2T_{00}$
against $w=R^2-r^2$. Integrating by parts twice gives
$4\int\mathrm{tr}\,p-2R\int_{\partial B}\mathrm{tr}_T p
=8V'-4RA'$. Changes of the boundary at first order cancel
in this combination, including a small change to geodesic
radius. A first-order clock change or tilt does not change
the coefficient about a flat stationary slice.

At a cut write $\phi=\sum_j Q_j b_j$ with the
[normalized radial and angular functions](WAVE.md), and
$\phi_u=\sum_j U_j b_j$. The improved source becomes

$$
T_{00}=\tfrac12\phi_u^2+\tfrac16|\nabla\phi|^2
+\tfrac13\phi\sum_j q_j^2 Q_j b_j .
$$

For any of these balls the gradient integral with weight $w$
is $R\int_{\partial B}\phi^2-3\int_B\phi^2+
\int_B w\phi\sum_j q_j^2 Q_j b_j$. Thus $D_R$ is a known
quadratic form in the values plus a second one in the rates.
For the unit ball about the chart centre define
$W_j=\int_B w b_j^2$ and $S_j=\int_{\partial B} b_j^2$.
Orthogonality gives

$$
D_1=\frac18\sum_j[W_j U_j^2+(q_j^2W_j+S_j/3-1)Q_j^2].
$$

The [finite algebra](Interior.lean) takes the geometry,
integrations and noise bounds as hypotheses. The unit ball
is common to the proposed chart. The 320 balls of radius
0.05 use each station's own centre. They fit inside the
proposed larger reconstruction of radius 1.07.

## 2a · Which inputs support a change?

**First test, including the drive.** At paired cut $t$ use
the electric average $P$ from the closing and the next opening.
At that same next opening take the independent loop $G$.
Using the calculated magnetic correction $m$, read
$Q=P/B$ and $U=hB(hP/2-(G-m)/k)/v$. Whiten the two errors
with variances $1.5$ and $3\alpha$, then rotate to diagonalize
the unit ball quadratic form. All sixteen weights are positive.
On the forecast choose the top fifth of one half and the
lowest fifth of the other, and reverse the roles. The
[exponential test](../wall_balance/VOLUME.md#2a--do-the-measured-powers-keep-rising)
uses only the independent errors for testing. Allocate 1%
to both directions on 28 histories and five panels. The
threshold is 8.795. All 28 individual histories resolve an
increase somewhere. L2-741171 also resolves a decrease
([scores](results.json) 59,354 and 2,750). These scores depend
strongly on the subtracted correction. Large values can come
from the accumulated central angle.

**Second test, electric only.** In the [follow-up](METER_PLAN.md)
use no calculated magnetic drive, loop report or contact word.
Using the first opening contrast and the paired electric readings
$y_t$ alone, estimate

$$
Q_t=y_t/B,\qquad
U_t=-\frac{h^2B}{v}\left(X_0/h+\sum_{s<t}y_s+y_t/2\right).
$$

Here $t=1$ is the first closing. This follows from $X'=X+hP'$.
It keeps the **unwrapped** accumulation. The expression in
parentheses has error variance $1.5(t-3/4)$ per component.
The eight errors within each vector are independent in the
ideal comparison. Across labels they share earlier errors.
Bound each vector's error norm by its standard deviation times
the square root of the upper chi-square quantile with eight
degrees at tail $0.01/(2\cdot5655)$. The union bound covers all
5,655 paired labels and both vectors. The same bounds apply
to every station, both time directions and every ordered pair
without treating histories or labels as independent.

Absorb the diagonal gains into each matrix. For the positive
and negative parts separately, the error in the norm of its
square root applied to the readings is bounded by the error
radius times the square root of its largest eigenvalue. Square
the nonnegative limits before subtracting. An increase is
resolved if a later lower limit exceeds an earlier upper
limit. Interchange the two for a decrease. This is a 99%
simultaneous comparison under the stated detector, excluding
model and numerical uncertainty.

| [Electric comparison](stations.json) | Whole balls with a rise | Station histories with a rise |
|---|---:|---:|
| Earlier neutral | 8/8 | 590/2,560 |
| Earlier unconditioned | 4/8 | 221/2,560 |
| Earlier paired | 4/4 | 430/1,280 |
| New unconditioned | 1/4 | 13/1,280 |
| New neutral | 3/4 | 295/1,280 |

There is no resolved decrease on this second test. The wider
intervals allow decreases, including on L2-741171. Some
individual lower bounds on the increase **per coupling**
are shown below. Each origin labels the two cuts. Each
receiver can calculate every entry on its own sphere
after delivery.

| History | Centre | Labels | Lower bound on later $D_R$ minus earlier $D_R$ |
|---|---|---|---:|
| L2-741171 | 0 | 1 to 662 | $6.90\,10^{-6}$ |
| L2-741171 | 319 | 1 to 393 | $3.43\,10^{-7}$ |
| L2-761203 | 0 | 1 to 335 | $1.03\,10^{-4}$ |
| L2-761203 | 319 | 1 to 314 | $5.91\,10^{-6}$ |
| L2-761203 | Common unit ball | 1 to 389 | 74.75 |

## Independent calculation from the metric

[Station integration](station.py) rotates a northern quadrature
to every station. The [second calculation](independent.py)
uses edge singular vectors in place of the original angular
eigensystem. It integrates the [linear metric](GRAVITY.md)
directly at each centre. For a spatial Fourier component of
$p$ with wave vector $K$ the volume and surface integrals give

$$
\pi R^3 j_2(|K|R)\left(\mathrm{tr}\,p-
\widehat K^i p_{ij}\widehat K^j\right)
$$

times its phase at the centre. This follows by differentiating
the angular integral $4\pi j_0$ twice. The gauge plane drops
out. For each sign $\epsilon$ put $K=q n+\epsilon q' m$.
The contraction of the metric for the two waves becomes

$$
\tfrac13-\epsilon q q'(1+n\cdot m)/|K|^2.
$$

Use $j_2(|K|R)/|K|^2\to R^2/15$ to remove the singularity.
The [second integral](waves.py) matches the whole-ball formula
and the offset forms. All [individual classifications](independent.json)
agree. The largest absolute difference in the selected bounds
at 0, 319 or the common centre is below $5.3\,10^{-12}$.
These are numerical cross-checks.

## One wave the instrument misses

Keep the same two angular degrees. At the first closing put
an additional velocity $aY_1(\hat x)L(r)$ in one real unit
dipole component, with zero added field. Take $L$ to be a
combination of the second, third and fourth regular Robin
dipole functions. Choose coefficients orthogonal to their
wall values and to their weighted radial overlaps with the
first function. There are three unknowns and two constraints.
Independence of the radial functions makes any nonzero solution
normalizable with $\int_0^1 (1-r^2)r^2 L^2 dr/8=1$.

The added wall velocity and its normal derivative vanish.
Inside, projection onto the first radial mode also vanishes
by ordinary Robin orthogonality. The mixed volume term vanishes
by the second constraint. Use the same plane construction to
bring in this pulse and turn it off before the next sample.
The predicted $D_1$ at the first cut increases by $a^2$. No
measured opening, loop, closing, sign, transfer or delivery
is changed. This comparison concerns the leading field and
the first gravitational variation. It assumes no extra coupling
of the hand to an unobserved path.

For [L2-761203](hidden.json) the conditional first value is
0.0434 and the maximum over all sampled closings is 171.384.
With $a=14$ the first value is 196.0434, larger than **every**
later one. This amplitude deliberately tests identifiability.
It requires extra boundary work. A verified bound on that
work could exclude it. With the same phase convention, half
a wall time unit after that first cut the added dipole trace
is about $0.35908a$, or 5.03 for this example. That instant
is about 0.093 writes after the cut. A calibrated intermediate
measurement of the wall dipole would distinguish these two
solutions. It is absent from the tested menu.

The [spacetime paper's reconstruction](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2004)
uses compatible boundary readings over a time interval. A few
samples of a value and a time rate leave that premise open.
The same holds for the [entropy and area comparison](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2616).
Inferring an area from Einstein balance does not test that balance.
