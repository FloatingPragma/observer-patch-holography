# Could the statistical radii be angular distances along one beam?

**The calibrated templates would need changes of at least
49%, 8% and 20% respectively to remove a valley under arbitrary
increasing relabelling. The opening powers alone did not resolve
a valley at the planned confidence.** The test concerns one
ordered beam under focusing, or one common isotropic radial profile.
Different directions on anisotropic beams, surveys of different
sources and measurements on successive light cones are outside it.

[Design](OPTICAL_PLAN.md) · [Results](optical.json)
· [Calculation](optical.py) · [Finite checks](Ruler.lean)
· [Statistical ruler](README.md)

## 2a · A check independent of affine timing

Suppose that the inferred radii $r_i=f(\|\mu_i\|/\sqrt3)$ describe
angular diameter distance $D_i=Lr_i$ for one ordered pencil of
light, with one positive scale and regular affine parametrization.
Take positive distances before a caustic and assume null convergence.
In the convention of the [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
proposition on pencil areas and shape, let the two-dimensional
Jacobi matrix obey $J''=-P J$. For a twist-free pencil set
$H=J'J^{-1}=(D'/D)I+S$ where $D=\sqrt{\det J}$ and $S$ is
symmetric and trace-free. Trace $H'=-P-H^2$ to obtain

$$
 D''/D=-\tfrac12[\operatorname{Ric}(k,k)+\operatorname{tr}(S^2)]\le0.
$$

Thus $D_j\ge\min(D_i,D_k)$ for $i<j<k$, no matter how the positive
affine increments vary. The test needs only the assumed ordering.
It does not turn protocol order into measured affine range.

For the recorded $r_j$ form

$$
 m_j=\min(\max_{i\le j}r_i,\max_{k\ge j}r_k),\qquad
 \epsilon_*=\max_j\frac{m_j-r_j}{m_j+r_j},
$$

taking a zero fraction as zero when both vanish. Any unimodal
fit with each value in $(1\pm\epsilon)r_j$ needs
$(1-\epsilon)m_j\le(1+\epsilon)r_j$. The [finite algebra](Ruler.lean)
gives this lower bound. It is sharp for unimodality, since the
candidate $(1-\epsilon_*)m_j$ rises through the first global
maximum and then falls, weakly, within every interval.
This does not prove smooth Jacobi dynamics for a passing sequence.

Use the same delivered 157 [preparation calibration](../compass/LATE.md)
$\mu=X$ and every close from 22 through the penultimate active close,
including the reference label. The maximizing triples are

| L3 | Close labels | Statistical radii in units of L | Minimum relative error |
|---|---|---|---:|
| 1573001 | 54, 66, 399 | 0.43593, 0.14761, 0.86817 | 0.49408 |
| 1573002 | 22, 23, 53 | 0.51569, 0.43558, 0.81897 | 0.08421 |
| 1573003 | 24, 38, 464 | 0.68257, 0.45040, 0.93581 | 0.20493 |

## 2b · How much does the meter itself resolve?

Now allow unknown mean vectors. Use the calibrated opening average
errors conditional on the template trajectory. This check uses
the full vector, with no auxiliary threshold. In the ordinary
[repair](../../unison_shuttle/law.py) the offer **difference** drives
the transfer and turns. Closing readings affect later priorities.
The independent opening average errors do not choose the route.
Conditioning on an arbitrary signal-dependent choice of windows
would invalidate the comparisons.

Write $q_i=\|\mu_i\|^2/3$. In each window of $n$ readings the sum
$\sum\|Y_i\|^2/3$ has a noncentral chi-square law with $3n$ degrees
and noncentrality $\sum q_i$. Select three ordered disjoint
equal-width windows by the preceding load templates alone.
At every power-of-two width and middle window take the left and
right windows with the greatest predicted average powers. Let
$a$ be the smaller predicted flank mean of $q$ and $b$ the
predicted middle mean. Maximize their difference divided by
the sum of the predicted standard errors, equivalently

$$
 \frac{\sqrt n}{4}\,[\sqrt{6+4a}-\sqrt{6+4b}].
$$

The expression increases in $a$, justifying the two flank choices.
Use the actual opening sums to invert the noncentral tails. Bound
each flank mean from below and the middle mean from above. Check
the numerical tails independently by a Poisson mixture. Each
one-sided tail is $1/900$, for simultaneous coverage at least 0.99
over these nine bounds under the calibrated assumptions. This
follow-up reuses the same measurements. The three groups need
no constant signal strength within a window.

| L3 | First labels | Width | Flank lower | Middle upper | Flank lower |
|---|---|---:|---:|---:|---:|
| 1573001 | 386, 511, 606 | 16 | 4.721 | 9.925 | 1.780 |
| 1573002 | 41, 47, 53 | 2 | 0 | 13.249 | 0 |
| 1573003 | 85, 131, 457 | 32 | 5.101 | 6.260 | 8.788 |

A smaller middle upper bound than **both** flank lower bounds
would give a strict valley. Each flank has some entry at least
its mean and the middle some entry at most its mean. The
calibrated function $f(\sqrt q)$ is increasing. All three meter
tests remain inconclusive. The structural limits above rely on
the load-to-mean law and cannot be quoted as these confidence
limits.

## What would connect the ruler to curvature?

A genuinely independent comparison could measure the apparent
solid angle of a target with known transverse area and compare
$D^2=dA/d\Omega$ to a scale fixed on a separate calibration.
The [transverse route](../transverse_area/GEOMETRY.md) describes
one possible timing calibration and the excess travel it needs
to control. A common affine normalization and the near-centre
coefficient of $D/\lambda$ would then test a null Ricci
contraction. The present signs measure neither shear nor that
normalization. An independent geometric reference, identification
of the same source and the [fixed-volume comparison](../nested_volume/RIM.md)
are still missing.
