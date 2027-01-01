# Three more delay comparisons on the grant at 75

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Under the [short-wait hypothesis](WAITING.md), the gap ratio at 170 and 131 is forced to be $13/2$ on the base purchase and with one more unit at 33 or 54. Give that unit to 75 instead and both ratios are free to vary together. **Three further equalities between individual payment delays suffice, and no two do** in the family below.

Use opening A after 18[57], the ten buyers with 27, 50 and 71, and the extra unit at 168. Compare the [four purchases](REPORTS.md) retrospectively. At 170 take the intervals between lifetime credits 20, 23 and 35. At 131 use 29, 31 and 46. The ordinary signed prefixes through the last stop agree across all four purchases at each reader. Their longest payment chains still have lengths 4 and 26. Separately registered reports can differ.

## What the observers would measure

Keep the eleven [timing books](WAITING.md#what-the-observers-compare) and constant positive conversions within each purchase. For a payment after an intake closes, record its issue position from one through three and the ordered list of further payers in the receiving intake. Measure the interval **between the closes**, including handling. For lists of length zero or one assume equal delays when the directed contact, issue position and list are identical. The [replay](third.py) finds 526 such payments in each of the first three purchases and 524 with the unit at 75, out of 540 each.

On the purchase with the unit at 75 select these four payments. Each is the third issue after the close at 46. At 71 the remaining payers are 96 then 100.

| Delay | Sending close at 46 | Receiving close at 71 |
|---|---:|---:|
| $d_{107}$ | 107 | 70 |
| $d_{126}$ | 126 | 85 |
| $d_{129}$ | 129 | 88 |
| $d_{145}$ | 145 | 100 |

For instance $d_{129}-d_{107}$ is the interval 70 to 88 at 71 less the interval 107 to 129 at 46, after converting units. Clock origins cancel. For either observer's consecutive gaps $g_1,g_2$, exact elimination gives

$$
19(2g_2-13g_1)=
423(d_{129}-d_{107})+4(d_{145}-d_{107})+526(d_{145}-d_{126}).
$$

Thus even **one weighted reading** of zero suffices if the observers can measure that combination. The three differences are independent under the short comparisons. The minimum of three applies only when each extra assumption equates two individual delays of the same contact, issue position and two-payer list.

## Why two equalities fail

The replay eliminates the short comparisons from all 38 candidate pair differences and from each target $2g_2-13g_1$. The two targets have identical nonzero remainders. No two candidates span that remainder. Exactly 31 of the $\binom{38}{3}$ triples do. On every purchase the [adjusted handoff dates](ELEVEN.md#what-the-timing-assumption-buys) give unit delay on every selected payment and extend strictly through the signed histories. For each failed span test a small perturbation preserving its equations changes the target while preserving strict order. This reasoning uses completed books. [At earlier receipts](WHEN.md) fewer comparisons may be available.

**Control at 215.** The [receipt and immediate reply clock](NEIGHBOUR.md) gives the same six windows on all four purchases. Its regularity still excludes $13/2$. The alternative four-prefix dates with increments 46 and 40 fit just those six stops with a regular period in $(2134/3,808)$ on the base and $(2248/3,808)$ on the others. The dates at $B_2,B_3,B_5$ remain 1904, 2712 and 4562. The earlier contradiction between a period below 808 and one above 925 therefore persists. Neither regularity at 215 nor the repeatability of the delays was measured here.

Run `python3 -IBS third.py` in this directory.
