# Can one fixed local direction carry the measured impulse?

**1 · Home 0 only.** Use the three earlier L3 starts and the
new 1020040 complete settlement. This is a follow-up to the
[single-home test](HOME_PLAN.md). Each clock and every window
are as there. Use the raw four-write forecast on every start
and on the quiet subset separately. No further model fit.

**2a · Directional comparison.** Project the three individual
readings onto the sum-zero plane in an orthonormal basis.
Correlate the two components of the forecast weight with both
components of the four-write impulse to get a two by two matrix.
Use the electric and imaginary detectors separately. Whiten
each side with the exact covariance, combining shared endpoints
and overlapping windows first. Keep the transfer subtraction
on the electric meter.

Under a zero response in these contrasts use the upper tail
of chi-square with four degrees of freedom on the squared
matrix norm. Under rank at most one use the same upper tail
with two degrees of freedom on the smaller squared singular
value. Projecting perpendicular to the true left response
direction leaves a pair of independent unit Gaussian errors.
Choosing the best direction can only reduce this residual.
Allow 0.01 across 32 tests. If either covariance is singular
report no result. Require agreement of both instruments for
a resolved second direction. Retain the control of a true
one-direction response.

**2b · Spatial meaning.** This measures the minimum number of
independent directions in a fixed linear response of these
three contacts on one clock. A turning scalar response need
not have a fixed direction. The two-dimensional projection
cannot itself measure radial depth, spin or polarization.
