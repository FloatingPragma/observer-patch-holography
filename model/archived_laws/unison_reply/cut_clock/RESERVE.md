# Can one delivered history weigh the electric contribution?

## 1 · Repeating the comparison with fresh imprecision

The first [cut study](PLAN.md) used one common meter background.
At k=8 the opening-only cut sums differ from their means by 2.995
against standard deviation 1.5. Combining the opening and closing
readings after seeing this discrepancy gives plausible readings.
Test that combination on a separate sample.

Use the first 48 seeds from 2022001 onward with the two off-cut
release errors on write 8 below −1 on 1–2 and above 1/2 on 9–18.
Apply no filter on earlier draws. Take the 24 quiet k=8 settings
in [driver order](run.py), twice. Use a distinct seed in each
setting. Keep the same controlled loads, ballots, contrasts and
winners. Use the new seed for both the offer stream and the
ordinary hand stream with suffix 638. No subdivision or replacement
of hand uniforms. Run every settlement with the full Collider and
second-order checks. Retain failed paths. Use all six receivers
and the same origin clock.

## 2a · Predict without polarity or gains

At seal use observer 0's delivered readings. Give the reader the
cut address, the common orientation, the hold interval and the
meter calibration. Hide the polarity, load words, order and all
hand answers. On each edge average its closing meter on writes
1…8 and its next opening mean on writes 2…9. The standard error
is √(3/16) per edge. Use each noisy instrument once.
Nothing on the cut selects the seed. Before release these edges
connect two singles after the initial cancellation. On release
the crossing is ordered between the other two contacts by the
off-cut preparation.

Let m be the mean of the six inward averages. Estimate the extra
kinetic term as $(m^2-1/32)/2$. Include negative estimates.
Map the 95% normal interval for m through the square to bound
the energy. Retain separate opening and closing estimates.
Compare energy with the conditional work predicted by the six
verified transactions. Test the binary decision of nonzero cost
versus neutral at $|m|>1/2$ on every settlement.

## 2b · Withhold the crossing

Use only the other five averages to predict the 2–9 meter average
and to choose a signed hypothesis −1, 0 or 1 by rounding to
nearest with clipping. The difference of the 2–9 average from
the other five has variance $9/40$. Check the 48 squared
standardized residuals against the central 99% chi-square interval.
Also score a local decision with only home 9's own meter on 2–9.
A choice using the other five meters needs imports.

From the five-edge classification and the recorded experimental
settings alone predict the sign probability at 9 using the frozen
[clock calibration](clock.py). Compare log likelihoods with zero
and reversed electric phase, erased phase and one omitted free
turn. Include misclassifications. Do not use the read at 9 to
choose the hypothesis. Require log likelihood ratio above ln 100
against each for a strong comparison with all four alternatives.
This tests a specific component of the field work, using the
declared scale and quiet probes. Independent rest energy, the cost
of the apparatus and a proper-time calibration remain open.
