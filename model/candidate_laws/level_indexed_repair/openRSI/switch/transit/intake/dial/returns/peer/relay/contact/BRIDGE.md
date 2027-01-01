# The middle reading at 131 is early on both comparisons

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Compare three payments along 170 → 131 → 96. The same middle payment falls earlier as a fraction of the full span at 131 than at either neighbour. This holds for **all 277 complete comparisons** when each observer dates its own entries by any fixed nonzero nonnegative mixture of receipt count and total signed entry count. Independent choices of weights, origins and units do not remove the discrepancy.

[Signed records and grants](REPORTS.md) · [Exact replay](bridge.py) · [Waiting for further payers](WAITING.md)

## Follow the payments

Use both menus on opening A. The three [selected pulses](REPORTS.md#what-each-observer-has) at 170 each close an intake. The first issue after each close goes to 131 and the corresponding receipt closes an intake there. This holds on all 296 matched trials. Continue from each of those three closes at 131 by the same rule to 96. All three transfers qualify on 139 S trials and 138 D trials. On the remaining 19 at least one required transfer fails this rule. For instance on S106 the last payment to 96 is a second issue.

For each observer write $q$ for the second gap divided by the first. Each ratio lies between the two ratios obtained from its receipt counts and signed entries separately. Indeed the mixture gives a weighted average with weights proportional to the contributions to the first gap.

| S | D | $q$ at 170 | $q$ at 131 | $q$ at 96 | Minimum delay range on 131 → 96 as a fraction of the longer span |
|---:|---:|---:|---:|---:|---:|
| 129 | 127 | 4 | 6 to 15/2 | 21/5 to 14/3 | 4/119 |
| 8 | 9 | 4 | 31/5 to 8 | 21/5 to 43/9 | 4/117 |
| 2 | 2 | 4 | 31/5 to 8 | 21/4 to 43/7 | 1/900 |

Call the fraction of the span at the middle reading $p=1/(1+q)$. Every row gives $p_{170}>p_{96}>p_{131}$. The fraction at 170 exceeds that at 131 by at least $2/35$ and that at 96 by at least $1/130$. These are comparisons of local readings available without converting units.

## What the difference means for delays

Suppose dates admit positive affine conversions to comparable units for this purchase. On either leg write $S,T$ for the sender and receiver spans, $p_s,p_t$ for the middle fractions and $d_1,d_2,d_3$ for the three elapsed delays between corresponding intake closes. These include handling. Subtracting the endpoint interpolation gives

$$
d_2-(1-p_s)d_1-p_s d_3=(p_t-p_s)T,
\qquad
d_2-(1-p_t)d_1-p_t d_3=(p_t-p_s)S.
$$

Both interpolated values lie between the endpoint delays. The delay range is therefore at least $|p_t-p_s|\max(S,T)$. The middle delay lies below the interpolations on 170 → 131 and above them on 131 → 96. On that second leg the least difference of fractions in the last row is $7/50-5/36=1/900$. Thus **even the closest intervals exclude a repeatable delay** for these clocks.

The bound is sharp for an isolated leg with three payments. Choose the closest allowed fractions, equal spans and a sufficiently large positive offset. The first and last delays agree and the middle one attains the bound. This construction makes no assertion about the other payments in a complete book.

## One reading to test an open ratio

Take the base, S33, S54 and S75. On each purchase the [short-wait equations](WAITING.md#what-the-observers-compare) imply equality of the following pairs of gaps in comparable units. Each line uses its own observer’s clock.

| Observer | Lifetime credits | Signed entries after purchase |
|---:|---|---|
| 170 | 20, 23, 35 | 6, 12, 36 |
| 131 | 29, 31, 46 | 10, 15, 45 |
| 96 | 53, 58, 79 | 22, 31, 73 |
| 69 | 59, 62, 84 | 25, 32, 76 |

For the first three lines only the two sets of three equal delays are needed. Subtract consecutive delays on each leg. The fourth line is a further prediction. The first payment from 96 to 69 is issue one with a later payer 98. The next two are issue three with no later payer. The short-wait premise does **not** equate the first delay to the others by definition. The replay eliminates the short-wait equations on the eleven books and finds identical remainders for each first gap and identical remainders for each second gap. The [strict assignments](THIRD.md#why-two-equalities-fail) establish feasibility.

On S75 the [ratio is still free](THIRD.md). **An independently calibrated ratio between credits 53, 58 and 79 at 96 would predict the ratio at 170** under those two repeated delays, even without comparing clock units. Under the full short-wait conditions the same ratio must also be recorded at 69. This test uses records after the pulses. Establishing the correspondence would require an independent timing comparison. Counting raw credits or signed entries at constant prices has already failed the test.

[The first returns at 170](PAID.md) identify the 277 complete comparisons. [Withhold the three forward contacts](WITHHELD.md) to ask how much of the timing prediction survives on other payments. The [sharp interval and error bounds](LIMITS.md) use eleven books. A [quantum clock test](EIGEN.md) compares the shortest distinguishable changes of payee.

Run `python3 -IBS bridge.py` here.
