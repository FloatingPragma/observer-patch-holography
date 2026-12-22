# A direction from the conditional field forecast

Exploratory extension after seeing [the interval scan](PLAN.md)
and weak split scores, including the candidate at L2-246191,
label 22. No new histories. Keep all twelve and the
[first 24 labels](../balance/PLAN.md) fixed. Use only the
first opening contrasts and actual transfers to predict both
prices under the nonlinear [field reader](../relay/loops.py).
Check a second implementation and a one-spacing outward
shift of every initial contrast. Flag price changes over 0.0001
or changes to selected labels. These are conditional predictions,
not new detector readings.

On each start, use nonnegative weights proportional to the
predicted deficit where **both** prices are negative, divided by
the sum of the joint work variances. Use the same weights for
the separate opening, integrated loop and joint measurements
on the first 24 writes. Report weighted costs, predicted means,
and the pointwise upper test of the [first plan](PLAN.md).
Keep individual starts, a sum over starts and a sensitivity
sum omitting L2-246191. No search over intervals in this
comparison. Test signs with one-sided Gaussian tails. Multiply
by 3 instruments × 3 statistics × 14 panels. For an overall
comparison allow for three methods including the earlier scan
and split. The plans were made sequentially. The reported
adjustments describe the specified comparisons and leave out
broader research choices. A fresh run would test reproducibility.
