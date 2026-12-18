# How far can the two contributions be apart?

**2b · Conditional range.** On each 320-home history, early and
late, the two [measured contributions](MOMENTS.md) resist a
persistent twofold separation. This requires a particular response
to distance. The comparisons leave common expansion completely
free. A second test can bound common growth relative to a fixed
ruler if angular calibration is stable in time.

[Reader](moment_scale.py) · [Windows, contrasts and limits](moment_scale.json)
· [Lean implications](Moments.lean) · [Independent checks](test_moments.py)
· [Plan](MOMENT_PLAN.md) · [Replay](MOMENTS.md#replay-the-skies)

## 1 · What is supplied?

Use the same L2 deliveries, origins and angular frame as in
[recognition](MOMENTS.md). Home 0 or 319 can do each calculation
after settlement. Give the observer a centre. Model a signed
angular profile P on a shell of radius r by moments

$$
M_{\ell m}=b_\ell (r/R)^\ell\sum_j P_j Y_{\ell m}(n_j).
$$

This follows immediately for solid harmonic moments since
$|x|^\ell Y_{\ell m}(x/|x|)$ is homogeneous of degree
$\ell$. An exterior electrostatic potential on a surrounding
ruler R is an example after absorbing geometric coefficients
into the sensitivity, as in the [Toronto electrodynamics notes](https://www.physics.utoronto.ca/~phy1510f/p151020_cumullect.pdf#page=35).
For that example the sources must remain inside R. Here the
identification with the measured outward sums is a hypothesis.
We test instantaneous moments, with no delays, radiation,
aberration or screening. The two angular profiles can change
according to the measured load comparisons. There is no assignment
of a physical trajectory to a home. No retarded Maxwell field,
Einstein response or clock rate follows from this ansatz.

## 2a · Relative depth without a stable brightness standard

Call the initial term U and the later term V after whitening
**within each degree**. Use the local signed profiles $1-L_0$
and $L_i-1$ respectively. Assume equal strength per signed unit.
For label i, let $r_i$ be the ratio of the radius for V to that
for U. The mean is

$$
a_{i\ell}(U+r_i^\ell V),\qquad a_{i\ell}>0 .
$$

Each degree at each label may have its own gain. This absorbs
the initial term's entire radius dependence. A common change
of both radii can always be absorbed into those coefficients.
Even a common exponential change reproduces exactly the same
means. A difference in strength per signed unit would require
a new test.

For boundary k of one half or two, remove the direction
$U+k^\ell V$ from $U+V$ by orthogonal projection. Call the
remaining vector h. Its mean dot product is

$$
a_{i\ell}\,(r_i^\ell-k^\ell) h^T V,\qquad
(1-k^\ell)h^T V=\|h\|^2 .
$$

If $r_i\le 1/2$ throughout a window, the first contrast has
nonpositive mean. If $r_i\ge 2$ throughout, the second does.
Add the directions back in seam coordinates **before** computing
the variance, retaining all cross terms. The [finite proof](Moments.lean)
checks the sign and the common rescaling ambiguity. The reference
distribution for the meter errors is given below.

| L2 | Early labels | Early ≤ ½ | Early ≥ 2 | Late labels | Late ≤ ½ | Late ≥ 2 | Limit |
|---|---|---:|---:|---|---:|---:|---:|
| 6093 | 1–54 | 14.48 | 29.25 | 111–164 | 6.15 | 24.23 | 2.842 |
| 7093 | 1–28 | 12.16 | 24.36 | 59–86 | 5.39 | 24.38 | 2.941 |
| 8093 | 1–21 | 8.62 | 15.72 | 45–65 | 6.70 | 16.42 | 3.010 |
| 9093 | 1–14 | 9.06 | 11.86 | 30–43 | 4.43 | 14.15 | 3.178 |

Each entry is a measured contrast divided by its internally
estimated standard error. All exceed the one-sided limits,
with 95 percent simultaneous coverage for the sixteen tests.
In each window there must be some ratio above one half and
some ratio below two at this confidence level. **These may be
different labels.** There is no pointwise guarantee. Growth by
a factor of four or more between every early and late pair is
excluded because it would put the later witness above two.
The reverse comparison excludes the corresponding contraction.

## 2b · A clock test for a common shell

Now impose **one** radius for both distributions. Require fixed
positive calibration $b_\ell$ per degree and a positive common
gain $g_i$ per label. Let $s_i$ be the common radius divided
by the reference radius. In each degree the tuples predict
$p_{i\ell}=U+V$. Project the whitened meter onto this vector
and divide by its squared length. This gives a scalar of mean
$g_i b_\ell s_i^\ell$. For two degrees $d<e$ use identical
positive weights in each block, proportional to the inverse
sum of the two nominal scalar variances. Omit a label if either
predicted norm is below $10^{-8}$.

Let X,Y be the weighted early means of the low and high degrees
and U',V' the corresponding late means. If every late radius
ratio exceeds every early one by a factor at least F, then

$$
 F^{e-d} Y U' \le X V'.
$$

Multiply the corresponding inequality on each early and late
pair by the two positive low-degree contributions and sum.
[Lean](Moments.lean) checks both steps and the use of interval
endpoints. Use upper limits on X and V' and lower limits on
Y and U' for an upper limit on F. The reported ratio interval
bounds the cross product raised to $1/(e-d)$. Its endpoints
need not bound each individual radius ratio.

For a constant log rate h per period and minimum label gap m,
$F=\exp(hm)$ when $h\ge0$. Take $\log F_{\max}/m$.
Choose the pair of degrees minimizing the anticipated upper
factor with the means set to one. Selection uses only the
tuples, public geometry and declared precision. The first
analysis takes the first and last thirds of the full history,
including the last unpaired closing. The second retains the
same degrees, uses only paired readings and estimates errors
from the reserved middle labels.

| L2 | Degrees | First rate limit | Middle controls | Minimum gap | Second factor limit | Second rate limit |
|---|---|---:|---|---:|---:|---:|
| 6093 | 1, 6 | 0.001966 | 55–110 | 57 | 1.11867 | 0.001968 |
| 7093 | 1, 6 | 0.008907 | 29–58 | 31 | 1.29783 | 0.008410 |
| 8093 | 2, 6 | 0.012588 | 22–44 | 24 | 1.33978 | 0.012188 |
| 9093 | 1, 6 | 0.014281 | 15–29 | 16 | 1.29925 | 0.016362 |

The table rounds upper limits outward. Each method uses
simultaneous 95 percent limits for its own sixteen means.
The two methods reuse data. The bounds allow a steady ratio
and a log rate of 0.001. An upper bound alone establishes
neither prediction.

## How the middle labels calibrate the error

At paired label i take the average of closing i and the mean
opening at $i+1$. In the middle block take half their difference.
Conditional on driving contrasts and tuples, assume independent
Gaussian meter errors across labels and meters with stable
covariance on each meter. The two covariances can differ and
can mix angles arbitrarily. A middle difference then has the
same noise covariance as an outer average. The disjoint blocks
give independence even if averages and differences at the same
label would be correlated.

For a linear statistic with seam weights $w_i$, use the M
middle differences $d_j$ to estimate its variance by

$$
\widehat V=M^{-1}\sum_j\sum_i (w_i^T d_j)^2 .
$$

For positive true variance V, diagonalizing the quadratic form
expresses $\widehat V/V$ as a convex combination of variables
with law $\chi_M^2/M$. For $c>0$ the function
$x\mapsto\Phi(-c\sqrt{x})$ is convex on the positive line.
Condition on the variance estimate and apply Jensen's inequality.
The one-sided tail at the true mean is bounded above by the
Student tail with M degrees of freedom. Double it for two sides.
Use tail probability $0.05/16$ for the relative tests and
$0.05/32$ for each endpoint in the common-shell test. These
limits address separate families in a retrospective study.
They do not cover changing noise covariance over time.

## What still separates this from de Sitter

To identify h with HT requires synchronous labels on matched
clocks, common proper period T, a comoving source shell and a
fixed physical ruler. To get $HT=2\pi\theta/\log 3=3.00455$
also identify the [hand phase](MODULAR_CLOCK.md) through resets
with the limiting optical modular flow, using the L1 calibration
and no extra turns. All four upper limits contradict that
combination. A ruler that grows with the shell gives $h=0$
even for large physical growth. The pure [electric balance](BALANCE.md)
already predicts the observations without any radius.

The [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2009)
requires matched null directions, a compatible Lorentzian
description, the interval clock, agreement of rates or free
fall, and positive growth evidence for its de Sitter selection.
The new comparison supplies no independent physical ruler or
positive growth. A useful discriminant would be two calibrated
round trips to the same independently recognized profile,
with source and return delays bounded on the receiving hand.
The [existing exchanges](EXCHANGE_RANGE.md) identify partners
by address. They have yet to identify those partners with the
two measured contributions here.
