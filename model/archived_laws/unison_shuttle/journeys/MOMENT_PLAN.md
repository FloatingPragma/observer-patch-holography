# Does one receiver's electric dipole require three components?

**1 · Compare actual charge tracks to a separate detector.**
Use the five complete Shuttle surveys and the [tracked signs](PLAN.md)
at 0, checked at 1279. Previous studies used many of these
measurements. The trajectory design and nominal signal sizes
on the dipole are known. These tests are retrospective.
Take every active close with a following active opening and,
separately, the final interval with exactly one double and one
vacancy. Verify that each last sign is continuous through that
interval. Count the last-pair closes containing excursions
back to 0. Each origin counts $\pi/(6\log 3)$ per active label.
Alignment is supplied for the comparisons across homes.

**2a · Measured components.** Use the [existing round detector](../../unison_loom/moment_map.py)
at the normalized centres of the delivered faces, fixing its
geometry before scoring. The dipole uses the three Cartesian
components of its unit directions $U$. Use also the five
unit-normalized trace-free quadrupole components. Weight the
**next opening means** by angular differences between lower
and higher homes. Use no steering close. Keep the two bands
separate. Check the covariance from each edge counted once.

For each interval and band, let $X$ be the time-centred sum
of the corresponding functions of the signed positions from
the transaction reports. For the dipole only, also take two
partial tests within the last pair. Use each sign's own design,
removing the constant and the opposite sign's three coordinates
by orthogonal projection. In these tests allow the other sign
an arbitrary fixed linear calibration of its known directions.

* Project the independent meter time series onto an orthonormal
  basis of this design. Whiten the resulting columns. Test if
  **any one fixed direction could be absent** via the smallest
  squared singular value and a conservative chi-square tail
  with degrees of freedom equal to the design rank. Do not
  infer a rank when the design itself is deficient.
* Check the full predicted projected matrix against the
  observed one at the nominal gain. Test gains zero and one
  by the unit direction along the whitened prediction. Report
  the interval on a common gain for each separate comparison.
  For a common fixed fractional radius at unit response, gains
  should equal $r$ and $r^2$ in bands one and two respectively.
  Compare their intervals. Give the result separately for
  each history and each interval.
* Reserve 1% total detector error for five surveys, six designs
  and three comparisons per design (rank, projected residual
  and one two-sided gain interval). Keep the earlier work outside
  this family. Conditional on the opening contrasts and steering
  errors, the [independent Gaussian calibration](../cycles/METHOD.md)
  gives variance three per distinct next opening. Use both
  tails on the residual power.

**2b · What dimension would this establish?** A time-varying
dipole within a plane would have rank at most two after
centering. Include the moving point-pair interpretation,
with a common signed unit and a fixed electric reference.
No free changing dipole background. Check whether a fixed
affine plane for such sources can work. Contrast with the
response on a curved two-dimensional surface. Distinguish a
linear moment in the observer's description from volume,
an actual light speed or a gravitational reading.
