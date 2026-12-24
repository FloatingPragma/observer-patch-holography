# Do both meters see the predicted reversals?

**2a · Test one turn on a different set of starts.** The
[first comparison](results.json) leaves a zero forecast competitive
after one period. On that same panel, fitting a scale to each
quarter of the blind forecast gives about 0.85, 0.56, 0.33 and
0.41 on the loop meter. The electric readings give 0.89, 0.75,
0.52 and 0.26. These numbers informed the choice of a second
reader. They count as calibration.

## 1 · A fresh panel

Use the [same preparations and delivery checks](DESIGN.md) on 96
other Level 2 seeds from 1442093 to 1537093 in steps of 1000.
Settle Unison Spindle and Loom in the Collider. The final law has
not been found. Retain every short record and failed calibration.
Homes 0 and 319 use the same 24-report prefix and fixed fit.

## 2a · Two independent signs of rotation

Retain every group with period from 8 through 24 and all four
targets present, including the opening after the last target.
The lower bound separates targets by at least two reports. Count
a group only if it can be followed for the entire test. Keep its
membership the same on each comparison. As before, round up each
quarter period from the last visible report.

Let X be the loop forecast at the first hidden opening, and P
the filtered electric component at that opening. At the first
and third quarters test for positive and negative association
with P respectively. At half and full period test for negative
and positive association with X. Remove the other predictor
by least squares across the whole retained sample before taking
each signed product. Project the readings on the resulting fixed
direction and report the slope. Only the design and the availability
of the full turn enter this projection. No answer selects the weights.

For the electric measurement of report t average the closing
at t−1 with the opening at t. Average the closing at t with the
opening at t+1. Use these as the two readings in the
[electric check](ELECTRIC.md). The difference has variance three
before division by h k. These errors are disjoint between targets
of any one mode. Use the actual signed transfers only for grading
the electric measurements. The loop answers form a separate test.

Require all eight directed slopes to have positive lower limits
with one-sided Bonferroni coverage of 99% across both meters.
Also report the range after omitting any one preparation. If the
check fails, preserve every unresolved sign. With no residual
predictor, record a tie.

## 2b · Independent prediction

As a secondary check multiply the blind forecasts by exp(−j/4)
at quarters j = 1 to 4. Compare the total reduction in squared
error against zero, against holding X fixed and against reversing
P with the same attenuation. Test the final quarter against zero
separately. Use simultaneous two-sided 99% intervals for these
eight contrasts across both meters. Combine simultaneous modes
at the original detector before calculating variances.

Success concerns a surface response on this complete subset.
It cannot establish that an individual excitation persists,
nor resolve three-dimensional depth, proper time or gravity.
