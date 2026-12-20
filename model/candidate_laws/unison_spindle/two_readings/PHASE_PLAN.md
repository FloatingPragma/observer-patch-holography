# Does the electric phase explain the mixing?

**2a · Observer measurements.** The
[Universes phase test](https://github.com/muellerberndt/universes/blob/d45237f85edc5100ab404b515918f6f34c77dc6e/FIELD.md)
resolves a turn of the doublet over one write. Its
[source comparison](https://github.com/muellerberndt/universes/blob/ed3ee0c20c6c1f5a3b855c44c68e635a1e22f6c6/SOURCE.md)
finds a response to transfers in both long-wave bands. A
varying determinant phase could mix two fixed responses if
the receivers keep just the real part of each loop report.

**1 · Timing of choices.** Use the [same live generation](PLAN.md).
This comparison follows inspection of the local clock pilot
and the analytic first responses, during generation and before
grading the fresh starts. The 288 pilot preparations give a
local matrix-space statistic of 81.14 on twelve degrees of
freedom. They motivate a change of instrument. Retain the
original comparison. Unison Spindle supplies the records and
Loom the control. The final law has not been found.

## A check across seven writes

Write z for the vector of first contrasts in radians. A signed
sum around a corner gives its initial phase θ. Use the same
orientation for the circulation c at each closing and o in
the following opening average. Index both by the closing.
Reports are numbered from zero. The predicted phase at t is
θ plus the sum of c/3 up to but excluding t. Compare a delay
that omits only the last term.

Write b for the complex doublet reading. Form one sum per
preparation over all rings and t from 1 through 7. Each
summand is the product of

* the real part of b at zero rotated by θ/2,
* the sine of the latest o divided by six, with division
  inside the sine,
* the imaginary part of b at t rotated by half of the proposed
  phase at t.

For each timing separately divide the sum over preparations
by the square root of the sum of squares of preparation totals.
Keep a vanishing denominator unresolved. Use the two-sided
tail bound twice the exponential of minus half the squared
score. A timing preference requires the nominal reading to
survive and the delayed one to fail.

## Separate responses after the turn

Keep the first angle intact. Undo only the accumulated phase
since the first comparison. For block size d and ring length m
let a = 1/2 + √(3d²/(8m) − 1/4). Instead of c alone use
a c + (1−a) o. This gives both blocks and both ring lengths
the same rotation noise. Undo the positive accumulated phase
divided by three for the triplet and the negative accumulated
phase divided by two for the doublet. Use their real parts.

Test the rank of the local response summed over lags 3 through
7 and the common matrix space over lags 0 through 7, with the
statistics in the first plan. Condition on these measured
electric settings. The rank comparison concerns this instrument
with its realized angular errors. It cannot alone exclude a pair
defined with exact phases. Repeat both checks using only signed
transfers in the phase prediction. In that case the electric
level at closing is the cumulative sum of the signed transfers,
omitting the loop force. No fit to the later loop readings is
permitted in either version.

Use a cutoff of 0.001 for each of the six comparisons here.
They have a separate allowance of 0.006. No timing preference
translates a write to proper time. No statistic uses the
scheduler as an observer clock.
