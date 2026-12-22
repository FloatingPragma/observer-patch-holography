# Checking a small response with full settlements in each input interval

**1 · 2a · 2b.** After the [960 trials](results.json) the predicted
difference at fixed volume was only 0.0031 and 0.0147 nominal standard
errors. Both observed differences were negative. Keep those results.

Use the same prefix and [axis 0 reader](PLAN.md), both polarities,
both reference sizes. Compare the reference, matched volume and an
additional test at the same q as the matched test, holding the reference
angle instead of its volume. Hold the random draws in common within
each triple. No fitted parameters.

For each of the three comparisons below let Z be the independent
standardized opening difference, positive when the lower address has
the greater offer. Choose the following **raw input intervals**.

* At 294–295 split Z at minus the test and minus the reference
  normal quantiles. These yield three intervals. Both gates shut,
  only the test gates open, or all open.
* At each of 0–3 and 213–294 multiply Z by the selected polarity.
  Split this quantity at minus the reference and minus the matched
  widths. Both withhold the selected answer, only the reference
  width favours it, or both favour it. The wider fixed-angle control
  always takes the same answer as the reference at these edges.
* On 294–295 on write 6 take the two raw half-lines about zero.
  Keep this split even when no fallback is needed.

Use 54 intervals per size and polarity and 216 triples in total,
648 complete Thread settlements with the same checks as the
original experiment. Generate fresh noise per triple with seed
[1552002,182,index] in lexicographic order of size, polarity (−,+),
gate interval, 0 interval, 294 interval and fallback interval, each
from low to high. Map the relevant normal quantiles into their
intervals, preserving each pair mean. Apply the original switches.
Every arm runs from initialization and through an unrestricted
tail. Read the outcomes after settlement. Within a rectangle the
registered binary score is constant except at the probability-zero
ties. Prove this separately and verify every representative.

Weight each record by the product of its four input interval
probabilities. Sum actual agreement scores. Require all three
responses and both differences to match the analytic forecasts
within $10^{-11}$ for every size and polarity. Report the raw
representative counts as well. Equal weights on intervals and
an unadjusted angle are controls. The interval weights characterize
only those questions proved constant within the rectangle. This
is conditional integration under the calibrated offer law.
It supplies no new independent resolution for the raw count test,
the unrelated payload frequencies, later clocks or physical area.
