# How much waiting must the clock comparison control?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** A payment can arrive before the end of an intake. Its measured delay from one intake close to the next then includes a wait for other payers. On [six trials with a unit at 168](ELEVEN.md#two-calendars-on-exactly-the-same-books), observer 170’s predicted gap ratio **13/2** survives allowing different delays for different later payers. The precise premise can be weakened further. One purchase needs only a weighted comparison of two changes, provided the shorter waits have already been controlled.

[Exact comparison](waiting.py) · [Signed books with ten buyers](ten.json.gz) · [Eleven buyers](eleven.json.gz) · [Native acquisition](ten.py)

## What the observers compare

Use the three openings and the two [purchases with 27, 50 and 71](ELEVEN.md#what-the-new-grants-changed), each with a unit at 168. At 170 use receipts 2, 3 and 8 from 135, at local credits **20, 23, 35**. At 131 use receipts 1, 2 and 6 from 170, at credits **29, 31, 46**. The three matched payments from 170 to 131 each take the first issue after the sending close and end the receiving intake. At either observer let $g_1,g_2$ be the consecutive elapsed gaps after positive affine conversion to comparable units within this purchase.

Use the books of **46, 69, 71, 77, 96, 100, 131, 135, 168, 170, 174**. This selection uses the earlier signed records. It differs from the [eleven books that exhibit the longest paths](ELEVEN.md#which-books-exhibit-the-paths). We chose it to test the timing assumption.

For a matched payment keep the issue position among the first three issues after a close, before the next receipt. On the receiving book list all subsequent payers in that same uninterrupted intake, in order. Label each payment by its directed contact, issue position and that list. For example a payment to 96 followed by payments from 71 and 131 has a different label from a payment on the same contact that ends the intake. A delay runs from the sending close to the receiving close. It includes handling at both ends.

**Short waits.** Among payments with zero or one subsequent payer, assume equal positive delays only for identical labels within the same purchase. Use all payments with such labels within the selected books. Leave all longer waits free.

| Buyers | Opening | No later payer | One later payer | Two later payers | Does the short-wait premise force 13/2 at both readers? |
|---|---|---:|---:|---:|---|
| 10 | A or C | 399 | 127 | 14 | Yes |
| 10 | B | 404 | 122 | 14 | Yes |
| 11 | A or C | 393 | 128 | 21 | Yes |
| 11 | B | 396 | 125 | 21 | No |

Counts are per purchase. The proof uses completed books, including later payments. Matching the issue position and the later payers does not by itself establish equal physical delays.

## The remaining comparison on B with eleven buyers

Write $d(s,t)$ for the elapsed delay between closes $s$ and $t$. Each endpoint below is a local lifetime credit. In each row subtract the first delay from the second.

| Change | First payment | Second payment | Issue position | Later payers |
|---|---|---|---:|---|
| $X$ | 69[61] to 96[58] | 69[82] to 96[79] | 1 | 71, 131 |
| $Y$ | 46[107] to 71[70] | 46[145] to 71[100] | 3 | 96, 100 |

These differences can be formed by comparing intervals on the two endpoint clocks. For example $X$ is the interval 58 to 79 at 96 less the interval 61 to 82 at 69, in comparable units. The origins cancel.

Under the short-wait premise alone, the [rational elimination](waiting.py) gives the same identity at 170 and 131,

$$
4g_2-26g_1=25X+13Y.
$$

Thus **$25X+13Y=0$ is necessary and sufficient** for the predicted ratio. The two changes can cancel. Equal delays for both pairs suffice. If their absolute changes are bounded by $e_X,e_Y$, the error of the ratio from $13/2$ is at most $(25e_X+13e_Y)/(4g_1)$. The physical test needs independent rates over the cited intervals. A scale or a count chosen to enforce the identity cannot test those rates.

## Why the implication holds

Give each recorded close a variable $t_v$. For each retained label choose the first payment $p\to q$. Every further payment $u\to v$ with that label contributes the equation $t_v-t_u-t_q+t_p=0$. Exact elimination on these rows gives the following checks.

* In the first five purchases $2g_2-13g_1$ reduces to zero at both observers.
* On eleven-buyer B, neither row reduces to zero. The two changes $X,Y$ are independent modulo the short-wait equations. The residual $4g_2-26g_1-25X-13Y$ reduces to zero for each observer.
* Even if all other labels repeat, omitting the full label of either $X$ or $Y$ leaves both ratio rows outside the span. This last check removes a whole class of comparisons, not just the displayed pair.

There is a strictly ordered assignment on all six trials. As in the [existence check](ELEVEN.md#what-the-timing-assumption-buys), take the maximum handoff count from the purchase boundary at the selected closes and change the assigned date at 174[14] from 10 to 11. The [replay](challenge.py) checks unit duration on all included payments and strict order through all intervening signed histories. The gaps at each reader are 4 and 26. Consequently a row outside the span really can vary. Add a sufficiently small multiple of a null vector on which it is nonzero. There are finitely many strict inequalities, so they stay strict. This also permits small nonzero cancelling changes on B.

## What if only the final receipts are used?

Keep all individual delays for payments that end their receiving intake, even fixing them to their values in the unit assignment. Join each such payment’s two closes without regard to direction. On all six trials the component of 170[35] consists of exactly

$$
69[84],\ 96[79],\ 131[46],\ 131[47],\ 135[44],\ 168[29],\ 170[35],\ 174[27].
$$

Add $\epsilon$ to the assigned dates at just these eight closes, with $|\epsilon|<1$. Every retained delay is unchanged. Strict order between dated closes survives since its previous gaps were positive integers. Undated entries can be inserted in order again. Both last stops moved while the first two stayed fixed. Each observer’s new ratio is $(26+\epsilon)/4$.

This construction preserves every signed record and changes only a proposed assignment of durations. It shows exactly what the final receipts alone leave undetermined on this panel. No delay in free flight or rate of physical time has been measured here.

Run `python3 -IBS waiting.py` from this folder. The code matches directed ordinals using the original entries, checks the intake labels and verifies the equations and the eight-close component on all six purchases.
