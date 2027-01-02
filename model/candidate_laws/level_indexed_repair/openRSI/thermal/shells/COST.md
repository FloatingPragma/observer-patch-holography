# Can the cost of one fixed job weigh the source?

**2a and 2b · OW-26 · bounded Level 202 opening 1486.** No single fixed list of payment quotas can price the mass required by the [square-root clock and static spherical comparison](README.md). This holds for either sign of conversion, any additive zero and even a local price corrected for redshift.

[Signed books](records.json.gz) · [Replay](cost.py)

## A job the observers already know

Use the 96 joint admissions, zero shift and route, thresholds 113 and 118, treating each command and priority separately. All eight workers issue payments in every complete job. The [three-worker minimum theorem](../../../experiments/collective_current/phase_transport/half_rate/spatial/alias/capital/extended/README.md#minimum-for-every-workload) is background only. The proof below covers any number of workers, including the separate two-sender control. Workers start at clearance with one unspendable unit each. Observers 8 and 23 recover the new funds from their receipts. At fixed placement two workers get X and $1040-X$.

Fix the number of issues per worker. Keep ordinary doors, allow any affordable order and any extra grants to the workers, and stop at the quotas with leftover credit allowed. Price the **minimum additional grants**. The purchase order is a proposed experiment. The actual books supply the quotas, payments and opening funds.

For example, take every worker's issue count from the $X=416$ run funded at 3 and 10. From those same two payers the predicted prices are

| X at 3 | 104 | 312 | 416 | 624 | 728 | 936 |
|---|---:|---:|---:|---:|---:|---:|
| Extra grants | 312 | 104 | 0 | 208 | 312 | 520 |

Every directed payment count is fixed by the quotas and opening doors. Since each worker finished at its starting balance, its original funding equals issues minus receipts. Replace every shortfall and replay the original order. This attains the required lower bound, half the sum of absolute differences between the two funding lists. The reader checks all $4\times24^2$ comparisons of whole jobs within a start.

## When the last payments matter

Use command zero and the same 416 opening. Keep just the first 705 payments at 3 and 859 at 10. On the actual books, through those respective issues, 3 has received 234 payments from 10 and 107 from 8. Worker 10 has received 276 from 3 and 132 from 23. Now hold all other senders and allow reordering. The quotas send 287 to 3 and 235 to 10. The net shortfalls are two and zero. Each last issue pays the other worker, so whoever finishes first must receive a unit afterwards. The price is **three**. Reduce 705 to 704 and the last payment at 3 goes to 8 instead. The price falls to **two**.

**General rule.** Write $c_i$ for quota minus incoming payments from those quotas and $f_i$ for spendable opening funds. Start with $\sum_i[c_i-f_i]_+$. Draw an arrow from each positive-quota worker to its last destination. Add one per cycle on which every $c_i\ge f_i$. These are precisely the cycles with zero final spare at every member under the starting bill.

The first finisher on each such cycle must leave a unit unspent. Cycles are disjoint. Prepay the shortfalls and one extra at one member of each such cycle. If affordable issues stop prematurely, every unfinished worker has zero spare. Remaining payments must all stay among those workers, who must all finish with zero spare. Following their last arrows gives a zero-spare cycle, impossible after the extra payments. This proves sufficiency for any number of workers.

## The shape of every price

For varying donors U and V set $a=c_U$, $b=1040-c_V$. Their two shortfalls are $[a-X]_++[X-b]_+$. Fixed workers add constants. Ignore any cycle with a fixed member having $c_i<f_i$. Every remaining cycle containing neither donor adds a constant.

* A cycle containing U alone among the donors adds one for $X\le a$. On integer X this replaces a by $a+1$. A cycle containing V alone replaces b by $b-1$.
* A shared cycle permits neither separate shift. It adds one for $b\le X\le a$. If $b\le a$, the resulting donor cost is $a-b+1$ plus distance to $[b-1,a+1]$. Otherwise it adds nothing.

In all remaining cases the two shortfalls, with any shifts, equal $[a-b]_+$ plus distance to the interval between a and b. Thus every price is a constant plus distance to an interval. If strictly increasing on the six mixes it is affine on the last five. If strictly decreasing it is affine on the first five.

## Test against mass

Put $z=(2X-1040)/1040$. On the square-root branch the [two independent clock rows](README.md#what-to-test-with-light-and-a-released-probe) require
$$
M=M_0+\frac{Lz}{1+Bz},\qquad
F_i^2=F_i(0)^2\frac{1+a_i z}{1+Bz},
$$
with $BL>0$ and positive denominators. M is strictly monotone and strictly concave. It cannot be an affine conversion of one such bill. Even a positive sum of bills is convex.

**Other powers at 19 and 40.** The exclusion for M holds even using just these two clocks with any fixed common positive power p of their receipt counts. Write $t=(156+60z)/(156-60z)$. Their squared duration ratio is a positive constant times $t^{2p}$. In the stationary band at fixed radii and common cosmological term this ratio is fractional linear in M. Variation of the ratio and positivity of both squared lapses force strict monotonicity of M. Five collinear values of M would make the ratio fractional linear in t at those points. Clearing the denominator gives a combination of powers $0,1,2p,2p+1$ vanishing at five positive t. For $p\ne1/2$ the powers are distinct and the coefficients cannot all vanish. There are at most three positive zeros by repeated division by the lowest power and Rolle's theorem.

**Local units on the square-root branch.** For nonnegative mass, $M/F_i$ also increases strictly with M since $F_i^2=1-2M/r_i-\lambda r_i^2>0$. If a fixed station's local price were affine in the bill, then on five mixes some line h would satisfy
$$
[M_0+(BM_0+L)z]^2=h(z)^2(1+Bz)(1+a_i z).
$$
Here h absorbs the constant gain. Five equalities force a polynomial identity of degree at most four. At $z=-1/B$ its right side vanishes and its left side is $(L/B)^2>0$.

This excludes one family of source calibrations on that clock branch. It leaves other clocks, other operations and nonlinear energy conversions open. Run `python3 -IBS cost.py` here.
