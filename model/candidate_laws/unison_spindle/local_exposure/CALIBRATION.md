# Can a reader measure the exposure of one interval?

A relative response leaves an arbitrary overall gain for each
pair. This separate test asks for an absolute reading in units
of the calibrated electric and force instruments. It requires a
common conversion across the homes in one group. Use the same
Spindle records and matched Loom controls, counting each shared
field once. The final law has not been found.

This design follows the start of the settlements and precedes
the analysis of the panel. It supplements the [test without
counts](COUNT_FREE.md). Keep all its choices and failures.

## 2a · Observer measurements

Use each of the two chronological intervals separately in each
of the six sets of readings. Keep the two electric instruments
and the loop means. Allow only the covariance of one loop
reading. Hide the lengths, number of intermediate readings,
timing of any guards, hand signs, record labels and forecasts.
The station must know how to take a mean. This is a restriction
on what the reader receives.

Aim along the first electric instrument's three-contact impulse
vector normalized to unit length. Use the first coordinate on
an exact zero. The choice uses no reading from the interval's
other instruments. Project the held electric change and the
mean force on this axis. Repeat with the electric roles reversed.

Write $X$ and $Y$ for the sums of these two projections across
$m$ independent stations and preparations. Let $W$ be the sum
of the projected single-reading loop variances. Test a common
nonnegative response $b$ with arbitrary mean force at each
station. Conditional on the selecting instrument and the settings
in the [measurement model](DESIGN.md), $X-bY$ is centred Gaussian
with variance at most $6m+b^2W$ at the true response. This also
holds at zero mean force. Keep the whole set satisfying

$$
 (X-bY)^2\leq z^2(6m+b^2W),
 \qquad z=\Phi^{-1}(1-0.00005).
$$

This inversion allows a small denominator, disconnected sets and
no finite upper bound. Report the ratio $X/Y$ when both sums
are positive as a descriptive reading. Test the actual number
of reports only after inversion. One effective contribution
per report predicts that value. Do not select a root, ratio or
interval by the proximity of the target.

### Checks with the labels visible

On each of the six sets also check the calibration against
the known-length surface law. On a given interval let $O,C$
denote the two impulse vectors and $Y$ the mean force vector
before projection. For $n$ local reports, the model gives

$$
 O-C\sim N(0,12I),\qquad (O+C)/2-nY\sim N(0,3I+nK).
$$

The first comparison cancels the true impulse. The second uses
the telescoping electric balance. For each of these two checks
sum the squared lengths after whitening over the two intervals,
the three coordinates, all stations and all eligible preparations.
Use both tails of the chi-squared law on the full number of
coordinates. A discrepancy could involve the detector or
its calibration. Keep it even if the primary comparison passes.

The 24 exposure inversions and 12 calibration checks cost
0.0036 altogether at risk 0.0001 each. Intervals and instrument
choices overlap. The union bound needs no independence between
tests.

## 2b · Shared geometry

The result measures how much change accompanies a given mean force.
Calibration of the gain is essential. The reader can test exposure
without getting a report count as an input. An independent proper
duration, a force law in physical units and the behaviour of
transported clocks each need their own comparison.
