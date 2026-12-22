# Does a clocked phase help predict the next force?

**1 · Preparation.** Use the same two ordinary settled L3 surveys,
one at a time. The earlier [radial comparison](RADIAL_PLAN.md)
lost to a zero forecast on the long history. This is a different,
exploratory reader. Use active labels on the originating clocks
at the receiver's seal. No future transfer, close or opening
enters any prediction. A new sphere with the reader frozen will
be needed before assigning a general role to any improvement.

**2a · Forecast.** Predict each corner's calibrated imaginary
combination $z$ on the next write. For target $t+1$ allowed
inputs end at $t$. Use the eight most recent imaginary triplet
and doublet channels for a memory control. Extend with the
following features of the central turn. At each label $j$
average the four most recent closing readings at each edge,
advancing each by the signed transfers since that reading.
Let $c_j$ be the stored ring circulation of this mean.
At lags 1, 2 and 4 take the sine of the sum of the intervening
$c_j$ divided by 9 and by −6 respectively. Also take the
imaginary parts of the two complex traces rotated by these
angles. Include the lag-one transferred circulation as an
additional feature. These are regression features. No claim
of phase stability or of extrapolating noncentral matrices.

Fit one coefficient vector across all 642 corners on the
last 32 completed input and target pairs. Use a ridge penalty
0.01 per training row. No intercept. Refit before each
prediction. First scored target is label 129. Last is the
penultimate active label so a following opening is available.
Also use the past-only memory control, zero, and two controls
with the same features. In the first remove each contemporaneous
transfer from that label's closing estimate and remove the
additional transferred feature. In the second reverse the
angles and refit.

Score $-Bz$ in native electric units on all edges, the first
15 smooth components, and the first three. Use the two
independent outcome meters from the radial comparison.
For each, compare the full predictor against all four
alternatives and memory against zero. Use all eligible starts.
With predictions that can depend on earlier magnetic errors
apply the predictable Gaussian bound with 21 rates as in
the radial test, using variance $4(39/25)\sum\|B^\top d_t\|^2$
for forecast differences $d_t$ in the relevant subspace.
The following opening averages never enter a forecast. For
their differences retain all endpoint sharing and the exact
Gaussian interval. Allocate 0.01 over 60 two-sided comparisons
across the two histories, three resolutions, five contrasts
and two instruments.

**2b · Interpretation.** A forecast improves only when both
meters favour it over the specified alternative. A measured
force that is predictable at the native scale need not be
predictable from the smooth modes alone. The central drift is
motivated by the loop equation, with no metric or depth assumed.
This tests a local field response along the record clock.
