# When does the second return take twice as long?

**2a and 2b · bounded Level 202 · seed 1477 · q97.** Observer 170 can predict a change in the duration of two returns at 131 by looking at the order in which two neighbours paid it. The timing proof uses the books of six readers and a repeatability assumption on selected payments. The payer 135 is identified by 170’s own record. We need no dates from 135. A second test on the same books finds an earlier interval that 131 cannot date from its own entire signed history and the reports of 186.

Use the [five purchases after 18’s receipt 57](../../../../CLOCK.md#what-was-measured). Keep the two receiving priorities at 27 and count lifetime credits. The [paired registration](../../pairs.json) monitors 186 and 131 together. The signed orders, reports and payees are recorded. The durations below are conditional predictions.

## Two comparisons on the same books

At 186’s tenth receipt read the latest delivered mark $m$ of 131. On the other side, at what credit $j$ does 131 first learn that 186 reached 11? The answer is 68 or 70. At $j$ the mark jumps from 8 to 11. The first report of at least $j$ reaches 186 at credit 14. Thus the comparison runs from 186 to 131 and back, entirely on their own clocks.

For the timing question let $[i,j]_u$ be an interval between intake closes at reader $u$. In 131’s records take the return $E=[54,h]_{131}$ through 170 and compare it with $T=[57,58]_{131}$ through the same neighbour. Use the reply from 170 ending at credit $h$.

| Purchase | $m$ at 186[10] | $j$ at 131 | Payer then next payee at $j$ | Payers at 170[44,45] | $h$ | Predicted $T/E$ |
|---|---:|---:|---|---|---:|---:|
| A | 55 | 68 | 170 then 168 | 135 then 131 | 55 | 1 |
| B | 56 | 68 | 170 then 168 | 135 then 131 | 56 | 1 |
| +0 | 58 | 68 | 170 then 168 | 131 then 135 | 56 | 2 |
| +5 | 57 | 70 | 96 then 96 | 131 then 135 | 55 | 2 |
| +14 | 59 | 70 | 96 then 96 | 131 then 135 | 55 | 2 |

The +0 control separates these two questions. Its report reaches 131 at 68 as on A, while its second return should take twice the first. At the common stop 131[70] the recorded mark of 186 is 13 on A and B and 11 on all three additions. The table was derived from the archived trials. New purchases can test whether its associations persist.

## A short calibration before the two returns

Match each arrow by ordinal on its directed contact using [the resident comparison](../../../../README.md#which-comparisons-are-available). Each arrow denotes the delay between the intake close before the first service and the close containing the delivery. Assume that these delays repeat for the same directed contact among the displayed arrows in one purchase. Use constant positive conversions to comparable duration units. Observers can choose their own origins if the comparisons allow fixed offsets. No delay has to transfer between purchases. Write $r_{uv}=d_{uv}+d_{vu}$ for the sum of the two directed delays.

Each pair of rows has the same start and end. Every arrow appears in all ten books. All these entries lie in the payment past of 131[54]. The order of the two payers is available to 170 by its receipt 45. This receipt lies in the payment past of 131[58] but outside that of 131[57]. Thus 170 can make the comparison before the return ends, whereas 131 cannot use this report at the start of the second interval. The ancestry check establishes a route. Only the marks of 186 and 131 were registered here.

| Comparison | Intake closes |
|---|---|
| 1 | 96[51] → 131[28] → 96[53] |
| 1 | 96[51] → 71[70] → 96[53] |
| 2 | 96[60] → 131[33] → 170[25] → 131[35] → 96[62] |
| 2 | 96[60] → 71[80] → 100[61] → 71[82] → 96[62] |
| 3 | 96[62] → 131[36] → 170[27] → 215[13] → 170[28] → 131[38] → 96[67] |
| 3 | 96[62] ← 71[82] → 100[63] → 71[84] → 96[64] → 71[86] → 100[66] → 71[88] → 96[67] |

The first pair gives $a=r_{96,131}=r_{71,96}$. Subtract $a$ from the second pair to get $b=r_{131,170}=r_{71,100}$. The last pair gives $a+b+r_{170,215}=a+2b$, so $r_{170,215}=b$. The first arrow in the last row points left. Subtract its duration in this comparison of records. This uses no trip backward in time.

Now check the two later returns.

* The first is 131[54] → 170[43] → 131 at credit $h$, giving $E=b$.
* On A and B the second is 131[57] → 170[46] → 131[58], so $T=b$.
* On the additions the second follows 131[57] → 170[45] → 215[25] → 170[46] → 131[58]. The extra round through 215 gives $T=2b$.

Even without the three early comparisons the excess on the additions equals $[45,46]_{170}>0$ if the two directed delays between 131 and 170 repeat. Measuring this local wait would check the interpretation of the excess. The delays include handling, and the experiment supplies no flight or curvature measurement.

**Tolerance.** If each directed delay spans at most $\epsilon E$ within its contact, take the midpoint as reference. On A and B the four terms in $T-E$ give an absolute ratio error at most $2\epsilon$. On the additions add the six early rows with coefficients $(-1,1,2,-2,-1,1)$ to $T-2E$. All contact coefficients cancel. The sum of absolute weights is 42, giving ratio error at most $21\epsilon$. With additional ratio error at most $\delta$, the predictions remain disjoint whenever $23\epsilon+2\delta<1$. For example, $\epsilon=1/30$ and $\delta=1/10$ suffice.

## An earlier ambiguity even with unlimited memory

A and +14 have the same opening. Give 131 its entire signed history up to each close and the sequence of marks delivered from 186 since the cut. At 131 the 94 signed entries on A after the cut form an exact prefix of +14. The delivered marks from 186 also agree through credit 67. The first disagreement is at credit 68, with marks 11 and 8. But repeatable directed delays on the full resident comparison require the following earlier readings.

| Purchase | $[55,56]_{131}$ | $[56,57]_{131}$ | $[57,58]_{131}$ | Fraction $[56,57]_{131}/[56,58]_{131}$ |
|---|---:|---:|---:|---:|
| A | 1 | 2 | 1 | 2/3 |
| +14 | 1 | 1 | 2 | 1/3 |

The unit here is $r_{0,5}$ separately on each trial. Express each close date as an origin plus signed delays along a tree of matched payments. Every remaining edge gives a linear equation. Integer elimination verifies the table and shows that the gap ending at 57 is the first unequal normalized gap between successive post-cut closes of 131. The comparison for this last table uses the larger resident graph. The six-reader proof above stands on its own.

Any common causal rule assigning dates from just these inputs must give the same fraction on both trials whenever it gives strictly ordered dates. Arbitrary rescaling and shifting of its dates preserves that fraction. This excludes the specified information even with an unlimited record of it. A different peer, a separate clock or a retrospective comparison can supply additional information.

Run `python3 -IBS check.py` here. The [replay](check.py) verifies both priorities, the two-way reports by payment ancestry, the signed sums, and strict assignments at equal delays. [The registration replay](../../README.md#reproduce-the-result) also checks both service traversals.
