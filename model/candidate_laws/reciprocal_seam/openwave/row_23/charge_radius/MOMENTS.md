# How far do radius and speed determine the crossover?

This is a retrospective test of the [strict contact](README.md) and
the [mixed guide](../charged_sectors/README.md) on the same release,
with both outcomes already known. It adds a bound and a comparison
of the recorded prices. No new physical runs are claimed.

## An exact ambiguity on the same bond

Put x = 4R²/d² within each preparation at full electric duty. The
[price records](../birth_line/records.json) give x = 10404/11029
on the original return, 1 with balanced prices and 4624/6649 at
lowest flux. In every case the instantaneous current speed is d/2.
Compare the original with a lottery of the second and third returns,
using probability 727124/893349 for the second. Their mean x and
mean squared speed agree exactly. Means here average the individual
within-line variances. The exterior flux and the pooled address
histograms can still distinguish the preparations.

The lottery has a larger mean x² by 11361312500/808776653809.
This extra fourth moment of radius is accessible by multiplying two
independent squared displacement estimates conditional on the same
return. The weak work fraction is

    E[x²/(1+s²x)] / E[x²].

At s=1.029 it gives .50029073 for the original and .49469073 for
the lottery. Mixing the [actual fine-grid prices](work.json)
including the blanks before taking the static ratio gives .50031179
and .49471217. This ambiguity involves different exterior preparations
on the same instrument. It leaves the fixed single-line result intact.

## A general upper bound

On a stationary ground ray g let S be the signed electric sum that
couples to both writer and receiver, with its mean subtracted. Write
m for the squared transition matrix element of S to a line at gap w>0,
and Mⱼ = Σ m wʲ. Then M₀ is the variance of S, and M₂ is the mean
square of its instantaneous current i[H,S]. On the guide S includes
the winding. Its variance is a dipole variance in the circuit's
electric units. It has no assumed conversion to a three-dimensional
charge radius.

For the [positive spectral weights](../charged_sectors/PROOF.md)
the retained fraction is the average of w²/(w²+s²) with probabilities
m/(w M₋₁). For y>0,

    (y²−1)/(y²+1) = y−1 − y(y−1)²/(y²+1).

Apply this at y=w/s with s=M₀/M₋₁. The mean of y−1 vanishes.
The half point therefore satisfies

    s½ ≤ M₀/M₋₁ ≤ M₁/M₀ ≤ √(M₂/M₀).

The latter inequalities are Cauchy–Schwarz. Equality holds precisely
for one bright frequency, allowing degeneracy. This needs a nonzero
signal with positive weights. Arbitrarily signed populations need
another analysis. On the mixed guide √(M₂/M₀) is about 1.4173.

## Resolving both sides on the mixed guide

Keep the independently isolated first gap .02624607–.02624608 and
its dipole weight .03723447–.03723679. The sign relative to half is
the sign of Σ m Fₛ(w) where

    Fₛ(w) = (w²−s²)/(w(w²+s²)).

For every w>0, Fₛ(w) ≤ .301/s. At s=.5 there is also the bound

    F₀.₅(w) ≥ .89 − .115 w² − .23/w².

The constants were chosen after examining the moments. Clearing
positive denominators gives the two polynomials in [moments.py](moments.py).
Both are positive at zero with zero positive roots by exact real
root counting. Apply these bounds only to the remainder after the
first line. The first term itself is at least −m₁/w₁, and at .73 its
upper bound uses the smallest m₁ and largest w₁ since Fₛ is increasing
below s. With the [enclosures](moments.json), the sum is positive at
.5 and negative at .73. The upper test uses just M₀ and the first
line. The lower test adds M₂ and the remaining inverse-square moment
below 3.14. Thus **.5 < s½ < .73**. This settles both sides tested
in the earlier .5 and .8 probes without their gains. The full
resolvent calculation previously gave .655–.657.

The extra input M₋₂ is the squared norm of the odd solution to
(H−E₀)y = Sg. It is also the source's fidelity susceptibility.
Differentiate the normalized lowest line of H+λS at zero, choosing
its phase to keep the derivative perpendicular to g. The derivative
is −y, so the loss in squared overlap with g is λ² M₋₂ to leading
order. This suggests a separate source-return comparison. Here the
metric is computed from the calibrated generator. An independent
overlap measurement with such a bias has yet to be realized. The
calculation uses the same inverse operator as static response but
takes its squared norm, with no terminal work or fitted gain input.

The [existing isolation proof](../charged_sectors/PROOF.md#quantitative-certificate)
bounds ground-vector error by 10⁻⁸ and source-vector error by 10⁻⁶.
The commutator norm is at most 8 by row sums, with at most four hops
of magnitude 1/2 and signed changes at most four. This gives the
displayed M₀ and M₂ intervals, including all exterior leaks. The
metric trial is odd with norm below eight. Its rounded residual is
below 10⁻⁸. The true residual is below 1.04×10⁻⁶ including energy
and source errors. The odd inverse has norm below 40, so squared
norm error is less than .001. Remove m₁/w₁² with outward bounds.

From the repository root, using NumPy, SciPy and SymPy, run

```sh
p=model/candidate_laws/reciprocal_seam/openwave/row_23/charge_radius
m=model.candidate_laws.reciprocal_seam.openwave.row_23.charge_radius
python3 -B -m "$m.moments" | diff - "$p/moments.json"
```

The output SHA-256 is `39a140804b5b67f2422c090bbc0a2f8a2187858b2f70e65c3ff9c37cff1a9308`.
