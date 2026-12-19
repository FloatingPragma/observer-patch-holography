# How small can the charge chart be?

**Timing permits every distance to shrink. The measured dipole
adds a lower limit if one signed unit contributes its position
to the dipole.** On 1020040 the occupied positions must then
span at least 1.110 detector radii in one direction and 0.111
along every direction. The charge steps require a speed limit
of at least 0.150 radii per active write somewhere in this
history. The unit surface already satisfies these comparisons.

[Motion plan](MOTION_PLAN.md) · [Reader](speed.py) ·
[Results](speed.json) · [Finite proof](Speed.lean) ·
[Independent checks](test_speed.py) · [Width plan](WIDTH_PLAN.md)
· [Calculation](width.py) · [Bounds](width.json) · [Tests](test_width.py)

## 1 · Which positions are involved?

Use the [same five settled histories](README.md) and every
identified step between consecutive closes. The observation
at 0 is the [following electric opening](MOMENT.md) in its
delivery. Use the whole history and separately the final pair.
For the meter only, omit any close with a nonunit load outside
the component reachable in both directions from 0. This removes
seven closes on 818010 and none elsewhere. Keep all steps for
the speed bound even when reading only the pair. No inference
from a missing identity or a simulated position enters.

## 2a · A scalar prediction in the observer's records

Choose the axis $u$ of largest variation in the centred
three-column design $qU$. This uses the signed occupations
$q$ and supplied unit directions $U$, without opening means.
Round $10^6 qUu$ to integers $z_t$ and set
$w_t=nz_t-\sum_s z_s$ for $n$ retained labels. Define

$$
c=q^\top w,\quad A=\sum_t w_t Y_t u,\quad
\sigma^2=\|w\|^2 u^\top C u,\quad L=A-3.090233\,\sigma .
$$

$Y_t$ is the measured three-component dipole. The coefficient
in the formula rounds the one-sided Gaussian cutoff upwards.
The [reader](speed.py) uses the full quantile at $0.01/10$,
giving 99% simultaneous lower coverage in this ten-contrast
family under the stated instrument. Use a zero floor on
nonnegative quantities when $L\le0$.

**Interpretation.** Suppose the mean dipole is $qX$ plus a
fixed background for a stationary placement $X$ of the homes.
Let $x_i=X_i u$. The lower limit is on $c^\top x$ since
the time weights sum to zero. Neutrality gives $\sum_i c_i=0$.
With $m=\sum_i\max(c_i,0)$, $L/m$ therefore bounds the
projected span from below. The same procedure works with
an unknown constant brightness in the product of brightness
and length units. Varying brightness needs new calibration.

## 2b · A speed limit with unknown clock offsets

Require $|x_j-x_i|\le v(1+b_j-b_i)$ on each directed change
$i\to j$. Reference rates are equal with arbitrary constant
offsets. Give these edges two sets of nonnegative integer
weights $P,N$ with net inflows $c,-c$. Write $f=\sum P$
and $r=\sum N$. Weighting the bound on $x_j-x_i$ by $P$ and
the opposite bound by $N$ cancels every clock offset. Hence

$$
2L\le 2c^\top x\le v(f+r).
$$

The [Lean proof](Speed.lean) also gives attainment for this
one contrast in the relaxed problem. Find potential tables
$g,h$ whose increments on every directed edge are at most one
and satisfy $c^\top g=f$ and $-c^\top h=r$. At unit speed,
$x=(g-h)/2$ and $b=-(g+h)/2$ then attain the bound. These
potentials differ from the shortest hop counts. Ten `-flow.npz`
files carry both flows and both potential tables in sorted
edge order. Arbitrary-precision integer checks verify optimality
without trusting the optimizer. A scalar optimum need not
reproduce the rest of the readings.

| Start | Closes used | Span ≥ | Speed ≥ | Pair span ≥ | Pair speed ≥ | Surface speed sufficient |
|---|---:|---:|---:|---:|---:|---:|
| 717002 | 4,387 | 1.040 | 0.151 | 0.734 | 0.104 | 0.558 |
| 818010 | 506 | 0.757 | 0.089 | 0 | 0 | 0.502 |
| 919006 | 1,716 | 0.849 | 0.120 | 0 | 0 | 0.484 |
| 1020040 | 4,127 | 1.110 | 0.150 | 0.604 | 0.097 | 0.543 |
| 1130007 | 4,904 | 1.261 | 0.178 | 0.865 | 0.160 | 0.617 |

Lengths use the detector's radius and rates are per active
reference write. Lower limits round down. The last column
rounds up the greatest observed step chord for $X_i=U_i-U_0$
with zero offsets. This placement predicts the nominal dipole
and accommodates every identified step at the indicated speed.
The bound concerns the endpoints of each active interval.
It leaves the path between closes, substeps, retarded field,
and any independently measured light cone unspecified.

### Is there a direction with negligible spread?

On the same retained labels take the centred time basis $T$
and whitened dipole matrix $M$ of the [moment check](MOMENT.md).
Let $M_0$ be its conditional mean. For a fixed weakest unit
right singular vector $z$ of that mean,

$$
s_{\min}(M)\le s_{\min}(M_0)+\|(M-M_0)z\|.
$$

The last term has the law of the norm of three independent
standard normals. Thus $s=(s_{\min}(M)-4.033143)_+$ is a
conservative lower limit on the true minimum. The calculation
uses the unrounded quantile for a separate 1% family over ten
windows. This follow-up uses previously studied measurements.

For any unit direction $u$ let $W$ be the width of occupied
positions along it. Write $a_i=(T^\top q)_{:i}$,
$r_i=\|a_i\|$ and omit zero columns. Since $\sum_i a_i=0$,
subtract the midpoint of the projected range from every
coordinate. Weighted Cauchy in any unit output direction gives

$$
s\sqrt{\lambda_{\min}(C)}
\le \|T^\top qXu\|
\le \frac W2
\sqrt{\left(\sum_i r_i\right)
\lambda_{\max}\left(\sum_i a_i a_i^\top/r_i\right)} .
$$

The left side follows by undoing the whitening. A single
singular-value event covers every axis together. The full
history floors in start order are **0.189, 0.145, 0.141,
0.111 and 0.144**. All five final-pair floors are zero.
For the full histories this rules out putting the occupied
homes on a plane, including the [single ray forced by taking
every range at its upper limit](README.md). The bound is on
positions occupied at some time during a history. A curved
two-dimensional surface can have positive width on every axis.

### What follows for gravity?

The very same scalar measurement gives an independent use of
the [fixed flux implication](../propagation/Focus.lean).
Here $\mu$ is the mean electric signal indexed by edge and
opening, with any fixed edge offsets removed. Its contrast
has squared weight norm $B=\sigma^2/3$. By Cauchy,
$\sum\mu_i^2\ge L^2/B$ for positive $L$. This step uses
detector calibration alone.

Suppose the same signal gives physical flux $e\mu_i$ through
positive apertures $a_i$, with common $e>0$, coupling
$\kappa>0$, integrated energies $E_i\ge(e\mu_i)^2/(2a_i)$
and integrated mean focusing over six directions
$F_i\ge4\kappa E_i/3$. Then `Shuttle.Focus.fixed` implies
$\sum_i a_i F_i/(\kappa e^2)\ge 2L^2/(3B)$. The units and
[physical readings](../propagation/FOCUS.md) must refer to
the same cuts. The following lower limits round down and
reuse the speed contrasts, with no additional meter selection.

| Start | Squared signal | Conditional focusing ratio | Pair squared signal | Pair conditional ratio |
|---|---:|---:|---:|---:|
| 717002 | 16,890.10 | 11,260.07 | 62.74 | 41.82 |
| 818010 | 975.93 | 650.62 | 0 | 0 |
| 919006 | 4,689.74 | 3,126.49 | 0 | 0 |
| 1020040 | 20,399.48 | 13,599.65 | 56.96 | 37.97 |
| 1130007 | 53,815.58 | 35,877.05 | 46.88 | 31.25 |

These sums extend over different numbers of cuts. They cannot
be compared as instantaneous strengths. The apertures, conversion,
energy and optical response remain hypotheses. In particular
no beam deflection or clock delay has been inferred unconditionally
from a charge transfer.
