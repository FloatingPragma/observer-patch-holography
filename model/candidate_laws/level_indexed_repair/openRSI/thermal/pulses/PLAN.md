# Do two other clocks predict a received frequency?

**2a and 2b · OW-27 calibration only · bounded Level 202 opening 1486.** Test a transmitted train on both observers' own clocks. This is research on level-indexed repair. No claim of an optical trajectory, a physical redshift or a completed row.

## What was known

The [complete cycle](../PAYMENTS.md) already gives single-source histories funded only at 10. Inspecting those histories suggested 21 and 38. Each sends to the other every third receipt, neither gets funds, and the mean arrivals per receipt at the other end are below half. On these development data the Fourier peaks at the pulse counts have normalized heights above 0.48 and outrank the other nonconstant bins. Several other links do poorly. The link choice and 0.25 threshold are informed by this pilot. The mixed single admissions and their spectral readings have not been run for this study.

## What to measure

Start from the four first clearances in [the cycle acquisition](../acquire.py). Admit a single unit at a time with clearance in between. Each program lasts 1,040 admissions. Compare these three repeating blocks with the same purchases grouped by donor, all at 3 first and all at 10 second.

| Block | Repetitions | Expected receipts at 19, 40 | Expected receipts at 21, 38 |
|---|---:|---|---|
| 3,10,10,10,10 | 208 | 120,192 | 207,261 |
| 3,10 | 520 | 156,156 | 234,234 |
| 10,3,3,3,3 | 208 | 192,120 | 261,207 |

Use both commands, both intake priorities and both worker traversals. Keep every result. A single lap suffices if all doors return. In that case the same admissions repeat the payment words by [the service rule](../../../SPEC.md). Check all working payment matches, terminal hands, and one outgoing pulse per three local receipts with fixed phase at each sender. No counter is advanced for a time with no payment.

**Count prediction.** Using only the two leaf counts A at 19 and B at 40, predict the entire received pulse counts and tick totals at 21 and 38. The closed-turn equations of [the earlier balance](../RATE_TRANSFER.md#the-source-test) give C at 21 and D at 38 by C+D = 3(A+B)/2 and C−D = 3(A−B)/4. Predict C/3 pulses from 21 among D ticks at 38, D/3 from 38 among C ticks at 21. Any wrong value or unclosed cycle fails the count prediction.

**Separate spectral prediction.** In one direction let m be the predicted pulse count, N the predicted number of receiving ticks. On the receiving book set an indicator to one at each receipt from the sender and zero at other receipts. Compute the modulus of the discrete Fourier sum divided by m, in bins 1 through floor(N/2). Predict that for every repeating block, bin m is strictly largest and its height exceeds 0.25. Require both directions, both commands and both priorities. Count a tie or unresolved comparison as a miss. For the grouped control predict at least one failure of that spectral test with all count predictions intact. Report all bins that win. Do not replace a missing peak by the mean event rate. The clock unit is one receipt at the named observer.

This experiment changes the distribution and sequence of admitted work. It asks which aspects of the signal transfer are independent of delivery pacing. It does not establish that any grant is an independently weighed mass, or that a receipt defines a unit of proper time. An explanation using the admission and relay process alone is a live control.
