# Do two independent choices interact in readings back at the launch?

**2a · Observer measurements.** This final supplement uses
the [same 768 matched settlements](PANEL.md) on Unison Spindle
and Loom. The replays are in progress. This plan precedes the
first scores on them. Earlier two-reading histories informed
the timing, selection and predictions. The final law has not
been found.

## 1 · A pair of fair choices

Use all starts with at least 58 active reports. Use the
[marked transfers](../../unison_loom/later.py) on the first
27 reports. Among marked events at indices 19, 21, 23 and
25 choose the least pair of index t and contact e. Call its
choice B. It assigns an odd total on e. Reversing it moves
one transfer at t and compensates on e at t+1. Require the
same stop flags, all other transfers, loads after t+1 and
selected event on both assignments. Verify both legal
schedules. Drop an orbit failing any of these conditions.
Count missing, short and rejected cases.

Use both corners of e as the relay. The launching group
consists of all corners at least three corner steps from
both. Use every contact internal to the launching group
with an even incoming total on report zero. Require a
nonempty set. Exchange the signs on all these contacts
together, preserving the first transfers as in the
[opening experiment](PLAN.md). This gives choice A.
Keep the relative signs. The two choices are independent
fair signs under the calibration conditional on this
four-way comparison.

## What do the two groups read?

Make four predictions with the calibrated interaction
under both choices of A and B. Use only the opening
differences and the four transfer lists for the field
calculation. No answer from a loop, close or opening
average enters the prediction. Use each group's complete
loop reports and separately its complete electric circuits
with the same orthonormal projection and mean of close
and following opening as before. Remove time means of
each predicted direction per component. Score one vote
per start.

1. Does the relay read A before B? Use indices 0 through
   t−1 there. Take the inner product of the measured series
   minus the two-prediction midpoint with the half difference
   pointing to the actual A. Test a positive vote against
   probability 1/2.
2. Can the launch group read B? Use t through t+31 there
   and the same rule with A fixed. Test against 1/2.
3. At the launch group in the same window call the four
   predictions p, pA, pB and pAB in order of no reversal,
   either single reversal and both. Set

       v = (p − pA − pB + pAB) / 4.

   Take the inner product of time-centred v with y−(p−v).
   Test a positive vote against **3/4**. Under any additive
   mean in A and B the four signed score means sum to zero.
   With common symmetric continuous errors at least one
   pair has sum of success probabilities at most one if
   three means are positive. If at most two are positive
   the sum over all four is at most three directly.
   The [argument](Interaction.lean) needs no bound on
   the unknown additive means.
4. For the first test use the uncentred half difference at
   its first maximum norm as direction on the midpoint
   residual at index zero. For the third test use uncentred
   v at its first maximum norm on the nominal residual at
   t−1. These controls have a fair sign under independence
   of the later choice from earlier reports or of A from
   the earliest relay reading. Use two-sided tests.

Use the upper binomial tails for the six main comparisons
and count ties as failures. Remove exact ties on the four
early controls. Use 0.00001 per test. This brings the total
allowance including the [gain test](GAIN_PLAN.md) to 0.05.
Require all six detections and no early rejection for a
joint result. The opening and later events are matched
from the actual delivered records. The other predictions
supply no new observations.

**2b · Scope.** Both homes 0 and 319 compare the same
survey after delivery. A joint result would distinguish
an interaction from independent additive contributions
to the conditional meter means. The event at B is random.
This does not require the relay to choose after decoding,
identify a unique path or act as a clocked mirror. A
nonlinear surface wave can also give this result.
