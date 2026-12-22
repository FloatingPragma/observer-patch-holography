# Does a moving vacancy contribute with the doubles?

**There is a positive mixed term in the inferred dipole cost on
the longer history, conditional on the linear response and the
quadratic cost.** Directly squaring the noisy meter reports fails
to resolve the same contrast. Linear superposition in one meter
followed by squaring is sufficient to give this result.

[Retrospective plan](CROSS_PLAN.md) · [Deliveries](cross_view/hashes.json)
· [Calculation](cross.py) · [Results](cross.json) · [Checks](test_cross.py)

## 1 · Which movement survives identification?

Use both [original L3 settlements](../radial/LIGHT.md), with the
same unique vacancy windows, checked again at 0 and 1279.
Closes 161–271 on 1503001 have seven doubles. Closes 888–4,517
on 1513001 have two. The compared openings follow those closes.
The final cancellation is outside the measurement. The seals are
320 and 316, then 4,566 and 4,562. Use the reference interval
$\pi/(6\log3)$ per active origin write. The matched slots and
neighbour records fix the vacancy path within the window.
Individual double identities are unnecessary. No persistence
beyond that interval follows.

## 2a · Which contribution is identifiable?

Use the [three gradient modes](LATE.md) instead of the earlier
round harmonics. Project the negative occupancy of the vacancy
to $x$ and the positive occupancy of the doubles to $y$, each
with the inverse square-root eigenvalue. Treat them as row vectors.
Allow the following conditional mean for the three next-opening
meters, with all of $A,B,b$ unknown and fixed in a history,

$$
 \mu=xA+yB+b.
$$

The opening load contribution can be included in $b$.
The native longitudinal prediction uses identity maps.
Conditioning on paths leaves independent variance-three Gaussian
errors on the three components. Use the agreed words to project
$x\cdot y$ off constants, the six linear terms, twelve separate
quadratics and eight trace-free mixed terms. Normalize the
residual by its positive sum, as in the [single-population
calculation](BALANCE.md). The weights annihilate every separate
quadratic, and $\sum_t w_t x_t^\top y_t=\alpha I$ with $\alpha$
one third of the residual squared norm divided by its positive sum.
Consequently

$$
 \Delta e=\sum_t w_t\|\mu_t\|^2/12
 =\frac{\alpha}{6}\,\mathrm{tr}(A^\top B).
$$

The two weighted groups are mixtures of measured closes. Both
nuisance designs have rank 27. The identities hold for the exact
projections. [Controls](test_cross.py) check shifts, basis changes,
a reversed sign, independent additive terms and a degenerate path.

### A bound using the vector readings

Regress with an intercept. Each column of the two fitted maps
stacked vertically has covariance $3(X^\top X)^{-1}$ with
$X=[x,y]$ centred. To bound $4\,\mathrm{tr}(A^\top B)$, subtract
an upper bound for $\|A-B\|_F^2$ from a lower bound for
$\|A+B\|_F^2$. Use the squared trace of the sum divided by three,
with a five-error margin on the trace. For the difference whiten
each fitted column by its covariance $V$. Its total squared
whitened norm has a noncentral chi-square law with nine degrees
of freedom. Multiply the upper noncentrality endpoint at tail
0.00025 by the largest eigenvalue of $V$. This bounds the true
squared norm without treating the fitted product as unbiased.

| Start | Sum trace ± one error | Sum squared floor | Difference squared ceiling | Mixed cost floor | Unit prediction |
|---|---:|---:|---:|---:|---:|
| 1503001 | 5.33 ± 4.70 | 0 | 94.825 | −0.04109 | 0.00520 |
| 1513001 | 5.72 ± 0.27 | 6.430 | 0.970 | 0.01899 | 0.04174 |

The smaller residual tails are 0.105 and **0.0127**. The longer
record has some excess scatter. The intervals are conditional on
the fixed affine model and error calibration, and the comparison
was chosen after prior analysis of these histories.

### A control with no response fit

Let $P$ subtract the temporal mean and $W=\mathrm{diag}(w)$.
Compute $\sum w_t\|(PY)_t\|^2/12$ directly. Its noise bias is
zero because $\mathrm{tr}(PWP)=0$. Under the unit response
its model variance is
$[54(1-2/n)\|w\|^2+12\|PWP(x+y)\|_F^2]/144$.
The readings are $0.0944\pm0.1657$ and $-0.00263\pm0.02818$.
Neither separates the prediction from zero. These are the same
openings with a less restrictive analysis.

The positive bound is a finite consequence for one calibrated
electric contribution. A comparison of two particles exchanging
work would also need a measured response of each to the other.
A force, a mass, a distinct energy detector and a gravitational
effect remain open.
