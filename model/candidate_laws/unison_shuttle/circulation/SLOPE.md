# How much does the loop response vary?

**An arbitrary common shift and one time-varying spatial pattern
fail on 22 of 24 L2 histories.** The comparison allows any fixed
offset at every corner as well. It uses the real quadratures in
one survey at a time. These moments leave the sign of the response open.
A [distributional test](MIXED.md) resolves both signs on
one longer L3 history.

[First comparison](SLOPE_PLAN.md) · [Profile check](PROFILE_PLAN.md)
· [Measurements](slope.json) · [Receiver 0](slope.py)
· [Separate checks](test_slope.py) · [Finite implication](Curvature.lean)

## 1 · A derivative with a detector

Take the [same histories as the phase test](COMPACT.md).
An active label is a reference interval $\pi/(6\log 3)$ at
its origin. Count each distinct corner once on each active write.
Write $A,B$ for the noiseless complex traces of its triplet and
doublet. The [action calibration](../../unison_loom/ACTION.md)
defines the central displacement $x$ of one loop by multiplying
the two blocks by $e^{ix/3},e^{-ix/2}$. The derivative at zero
of the imaginary combination $z=(2\Im A-3\Im B)/5$ is

$$
k=\frac{2}{15}\Re A+\frac{3}{10}\Re B,\qquad -1\le k\le 1.
$$

The loop potential with weight $6/m$ has second derivative
$k/m$ at that point. [The proof](Curvature.lean) differentiates
this calibrated potential. This prediction follows from the
two trace measurements and the specified response law. No
physical phase displacement is performed on the sphere. A
negative second derivative of this potential would be distinct
from negative energy and from curvature of spacetime.

## 2a · Which signs can a receiver resolve?

The instrument for $k$ has independent Gaussian errors of variance
$97/300$. Condition on the contacts and feedback as for the
[current measurement](SOURCES.md). For $N$ readings bound the
ideal mean above and below with the Gaussian mean error. Bound
the mean square from below by inverting the noncentral chi-square
distribution of the summed squares. Its noncentrality is the
sum of the ideal squares divided by the error variance.

For each sign the fraction of readings of that sign is at least

$$
\max(0,(\overline{k^2}\pm\bar k)/2).
$$

Indeed $x^2+x\le 2\,\mathbf1_{x>0}$ on $[-1,1]$ and the other
case follows by reversing $x$. If this fraction exceeds the
reciprocal of the corner count, some write has two distinct
corners with the specified sign. The difference of these two
corner coordinates is a path incidence on the connected sphere.
An infinitesimal signed central variation on that path gives the
two endpoint terms in the second variation and no others.
This concerns allowed field variations of the action at fixed
records, with no claim about occurrence of a new history.

For the two complex traces separately, sum squares of both
quadratures and invert the upper limit with $2N$ degrees of
freedom and variance 3. A scalar matrix on the triplet would
give mean squared trace 9, on the doublet 4. The two limits
and three slope limits have 0.01 divided across $5\times42$
one-sided comparisons.

* On all 41 L1 and L2 histories, the positive fraction exceeds
  0.325. Each history forces two positive corners on some
  write. None of the lower limits resolves a negative fraction.
* The largest upper limits across those histories are below
  6.94 on the triplet and 3.39 on the doublet. Neither block can
  keep a pure scalar phase on every sampled loop. This tests
  local block response with the calibrated trace detector.
* The sign test leaves open local loss of convexity. Its
  inability to resolve negative slopes is compatible both
  with positive response everywhere and with a mixture.

## 2b · Could one common gain account for the changes?

Let $K$ collect all true slopes, time by corner. Remove row
and column means with orthogonal contrasts. An additive time
and corner profile then vanishes. If the response includes
at most $r$ further products of any time function and any
corner function, the remaining matrix has rank at most $r$.
Test on the aligned origin labels. The shape is
$p\times q$, with $p\le q$ after transposing if necessary.

Sum the squared singular values of the measured matrix beyond
the first $r$ and divide by the error variance. This best
residual cannot exceed the residual after projecting out a
**fixed** $r$-plane containing the true column space. Under
that rank hypothesis the latter has a chi-square law with
$(p-r)q$ degrees of freedom. The resulting upper-tail test
is conservative. Report the first rank retained at size
$0.01/42$ as a lower confidence limit. A limit above the
true rank would require rejecting that true rank. The search
over smaller ranks thus costs no further factor.

| Histories | Exclude additive alone | Exclude one extra product | Largest lower limit |
|---|---:|---:|---:|
| L1, sixteen fresh and the earlier 910326 | 12 of 17 | 3 of 17 | 3 on 910326 |
| L2, unmodified repeats | 24 of 24 | 22 of 24 | 10 on 593347 |
| [L3, ordinary 717002](L3.md) | 1 of 1 | 1 of 1 | 123 |

On L3 the mean lies between 0.1769 and 0.1796. The lower
limit on the second moment is 0.09748. The two scalar
block upper limits are 1.299 and 1.220 rounded up. The
moments alone still leave the negative fraction unresolved.

This is an exploratory follow-up to the moments. It measures
how many patterns are required for this detector combination.
It gives no count of physical dimensions, particles or gauge
generators. A nonlinear detector of a single varying input can
also produce a matrix of high rank.
