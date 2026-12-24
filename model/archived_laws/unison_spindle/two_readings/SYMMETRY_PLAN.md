# Can an uneven clock explain the mixing?

**2a · Observer measurements.** Test an implication of a quiet,
time-reversal invariant pair of real readings with the same
time parity. Allow arbitrary intervals between reports. Use
the same [Spindle preparations and Loom controls](PLAN.md) and
the reports delivered to homes 0 and 319. The final law has
not been found.

**1 · Timing of choices.** The 288 local clock pilot starts
informed the test. The new panel has been generated. Its
Collider replay is still in progress. This plan precedes
grading it. It adds five tests to the four earlier families.

Use the eight matrices of the local, electric and transfer
comparisons, and the original and rotated matrices after the
[spatial correction](SPATIAL_PLAN.md). Keep the earlier
conditions and limitations. A missing matrix or singular
detector covariance leaves the corresponding test unresolved.
Use the known detector covariance for each of the five
instruments separately.

Require the eight conditional mean matrices to have the form
$P K_t Q$ for one pair of invertible real matrices P and Q.
Allow every $K_t$ to be an arbitrary symmetric two by two
matrix, with $K_0$ positive semidefinite. There is no assumed
frequency, sign at later lags, stationarity test on triples,
or calibration common to different instruments.

## Two checks per instrument

* Bound a mistake in the sign of the first determinant using
  the smaller singular value squared divided by the largest
  eigenvalue of the four-coordinate covariance. Use the
  chi-square upper tail on four degrees.
* Take rows in order 11, 12, 21, 22. Whiten by the Cholesky
  factor L of that covariance to get the eight-row table T.
  Let J be the symmetric form for twice the determinant.
  Set F to the observed sign of the first determinant times
  $L^{-1}J L^{-T}$, normalized to unit operator norm. For every
  integer k from 0 to 4096 inclusive compute the least eigenvalue
  of $T^T T-kF$. Take the largest of these lower bounds, with
  zero as a floor. Use the chi-square upper tail on eight degrees.

Reject only if both tails are at most 0.0005. The allowance
for the five instruments together is 0.005. The same unknown
direction witnesses the bound at every k. Each instrument can
use a different direction. Preserve the observed signs, both
scores and the chosen integers.

**2b · Scope.** A violation concerns these finite averages
interpreted as the calibrated correlations of the same pair.
A driven response, fields of opposite time parity, different
lag selections for different entries, or a changing instrument
can violate this implication. A two-dimensional surface with
interactions remains an alternative. No clock rate is measured.
