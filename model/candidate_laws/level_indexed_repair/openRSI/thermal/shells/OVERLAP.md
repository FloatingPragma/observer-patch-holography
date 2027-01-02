# One half, two stationary descriptions

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Four consecutive purchases AABB give three windows AA, AB and BB. The second A belongs to the first two windows. The first B belongs to the last two. Observer 40 can use the **same receipt events** in both descriptions, even with a clock that prices every occurrence differently.

On command zero, if neighbouring pure windows AA and BB retain the proposed rate contrast $17/9$, the mean gap outside a central interval must exceed the mean inside by a factor **greater than 4.79** in at least one of those two shared halves. The [archives](WINDOWS.md#what-was-measured) determine the intervals. No such elapsed times have been measured.

## What to compare at 40

Each half buys 520 units, then clears. A and B fund workers 3 and 10 with (52, 468) and (468, 52) respectively. The second history repeats PPQQ. P gives 156 to 3 and 364 to 10. Q gives 316 to 3, 48 to 21 and 156 to 10.

For each half let T run from receipt 1 through the last, counting anew at the [decoded cut](WINDOWS.md#what-was-measured). Use both priorities separately. The [replay](overlap.py) matches directed transfers by ordinal on all eight books. Each table entry gives the first inner interval at 40 and, after m pairs of enclosures, the deepest interval of positive width.

| Command | Half | Last | First inner | m | Deepest |
|---|---|---:|---|---:|---|
| 0 | A | 102 | 3–97 | 9 | 41–43 |
| 0 | B | 54 | 3–52 | 9 | 27–28 |
| 1 | A | 102 | 4–97 | 8 | 47–49 |
| 1 | B | 54 | 4–52 | 7 | 27–34 |
| 0 | P | 90 | 3–85 | 11 | 33–34 |
| 0 | Q | 66 | 5–64 | 7 | 41–46 |
| 1 | P | 90 | 4–85 | 7 | 37–46 |
| 1 | Q | 66 | 6–64 | 7 | 41–43 |

Enclose the largest interval at 19 between the two receipts at 40 using only the signed order. Repeat back to 40. Suppose both windows containing this half assign a stationary conversion R from 40's durations to 19's throughout it. Each can have a different origin. Write q for the larger R divided by the smaller. With positive travel times, the outer duration at 40 exceeds the enclosed duration at 19 divided by the smaller R. The latter duration at 19 exceeds the new inner duration at 40 times the larger R. Each pair therefore costs a factor greater than q. This uses one elapsed reading per local interval across both descriptions.

If the two pure conversions differ by a factor at least C, then $q_1q_2\ge C$ across their two shared halves, whatever the mixed conversion. The examples use the pure contrasts from square-root pricing alone. They allow arbitrary mixed rates, absolute durations and histories.

| Halves | Command | C | Outer/inner mean gap | T/deepest duration |
|---|---:|---:|---:|---:|
| A, B | 0 | 17/9 | >4.79 | >17.49 |
| A, B | 1 | 17/9 | >3.94 | >10.74 |
| P, Q | 0 | 15/11 | >1.79 | >3.76 |
| P, Q | 1 | 15/11 | >1.52 | >2.96 |

Take the **larger across the two halves in each column separately**. For the first test let w count gaps inside the first inner interval and b those outside it within T. A mean-gap ratio at most L implies $T/\text{inner duration}\le1+Lb/w$. The product of these two upper bounds at the listed L is less than C. For depths m and n the larger deep ratio must exceed $C^{mn/(m+n)}$. The same tests apply in reverse order. Stepping two letters at a time gives 81 disjoint pairs of shared halves on AABB repetitions and 401 on PPQQ. Each pair needs its own pure contrast hypothesis.

## What could settle the difference?

Two identified pulses from 40 to 19 with unchanged travel and handling delay within a shared half give R directly as arrival spacing divided by emission spacing. If both descriptions predict those same spacings they must agree on R. Doing this in both shared halves forces the pure rates equal. Likewise, identifying both boundary cuts of each shared half as simultaneous in both stationary accounts fixes R by that half alone. The payment matches establish neither comparison.

The [fixed-radius rank test](WINDOWS.md#what-if-every-observer-chooses-a-different-formula) alone supplies no periodicity. For five successive half-duration vectors $h_i$, the pair vectors $D_i=h_i+h_{i+1}$ satisfy $D_1+D_3-D_2-D_4=h_1-h_5$, which can be nonzero even on AABBA.

If windows are only averages, conversion of a subinterval by the whole-window ratio can fail. In fact choose any positive directions $v_i$ allowed by the fixed-radius model on a finite sequence of N pairs. Put $D_i=\epsilon^i v_i$, take $h_{N+1}=\epsilon^{N+1}v_N$ and solve backwards $h_i=D_i-h_{i+1}$. For sufficiently small positive $\epsilon$, every $h_i$ is positive since $h_i/\epsilon^i$ tends to $v_i$. This preserves every chosen rate ratio, including equal AB and BA ratios alongside different pure ones. It is a control on totals and additivity only. It supplies no stationary timing of internal events.

Run `python3 -IBS overlap.py` here to replay the order and check the bounds with rational arithmetic.
