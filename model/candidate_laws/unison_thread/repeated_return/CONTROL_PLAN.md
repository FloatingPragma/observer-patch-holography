# Does the excess in M answers compared to A repeat?

**1 · 2a · 2b.** The earlier 157 comparison found 90 M positives
and 47 A positives on 335 early complete returns. The conditional
expectation of the difference is about 11.24. This statistic was
noticed after reading the scores. Use both existing ordinary L3
[Passage](../passage/PLAN.md) and [Phase](../passage/PHASE_PLAN.md)
settlements 1553001 and 1563001 as an archive control. They have
170 and 300 writes. Their original comparisons used the first 22.
These are existing histories. The paired answers have not been
extracted here. Do not choose a different detector, additional
history or later window based on the outcome.

Pool the two L3 starts for one one-sided check at 0.01. Reuse
[exactly the same selection](PLAN.md) through 75, starting at
d=23. Reverify complete settlement receipts at 0 and 1279 and
extract the two reset and answer signs. Reject the calculation on
any missing path, duplicate detector or per-sign disagreement over
1e-7 between the two independent propagation methods. No rescoring
a shorter prefix. Under the conditional ordinary hand forecast,
calculate the upper tail of M positives minus A positives by
convolving independent Bernoulli laws, one per distinct answer.
Pad each positive probability in M's favour by 1e-7 and each in A's
disfavour by 1e-7. That allowance is a numerical calibration, not
a rounding proof. State the separate counts descriptively. Check
the hand draw addresses separately against the simulator stream
solely as a coding diagnostic, with no use of draws in the forecasts
or scores. A repeat would motivate a detector and calibration review.
A miss would leave the initial sign imbalance exploratory.
