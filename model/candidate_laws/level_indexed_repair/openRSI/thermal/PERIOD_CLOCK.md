# How regular can the receipt clocks be?

**2a and 2b · Bounded 1486.** The first 20 releases of the [continuous record](STREAM.md) give two exits to collection at each leaf. The sum of squared two-channel readings is exactly four. Yet even giving every worker its own unit and origin, **equal time per receipt fails**. For command 1 at least one receipt gap must differ from its worker's nominal duration by more than 33.86% in a stationary comparison.

Take the first five blocks of 21, 38, 10, 3 before any intervention. Pool the eight signed books and erase all admission boundaries. Use only each local order and each matched issue strictly preceding its receipt. No ordering by laboratory command, service or clearance enters the timing test. In site order 19, 8, 21, 38, 23, 10, 3, 40 the complete door turns are $(1,3,4,4,3,4,4,1)$ and the receipts are $(3,9,7,7,9,7,7,3)$. The [two leaves](CENTRAL.md) each take three ticks and use each of their three doors once. This explains the four squares without a physical time or energy unit.

## Three payments suffice to see a problem

Write $u[j]$ for entry j, counting issues and receipts, and $u(i)$ for receipt i. In both commands the books give
$$
 8[4]\to21[5],\qquad21[9]\to8[5],\qquad8[10]\to21[10].
$$
Consequently
$$
 8(2)<21(2)<21(3)<8(3)<8(4)<8(5)<21(4).
$$
One gap of 8 strictly contains one gap of 21. The very next gap of 21 strictly contains two of 8. Constant positive durations at the two workers cannot do both.

## Sharp test using all payments

In a proposed stationary comparison allow a positive affine conversion of each observer's dates. Absorb its scale into that observer's nominal gap $p_u>0$. Allow each actual gap independently anywhere in $[(1-\epsilon)p_u,(1+\epsilon)p_u]$ for $0\le\epsilon<1$. This is a relative bound on each duration. Offsets are free. There is no requirement that workers start together.

Put $r=(1+\epsilon)/(1-\epsilon)$. The sharp boundaries are

| Preparation | Equation for the boundary $r_*$ | Infimum of $\epsilon$ |
|---|---|---:|
| Command 0 | $r_*^3=4$ | 22.70235808…% |
| Command 1 | $r_*^5+2r_*^4-2r_*^3-8r_*^2-7r_*-4=0$ | 33.86066970…% |
| Common nominal gaps for both commands | Same as command 1 | 33.86066970…% |

The first root lies between 1.587401051968 and 1.587401051969, the second between 2.023919339631 and 2.023919339632. The infima are $(r_*-1)/(r_*+1)$ and **are not attained**. Any strictly larger error allowance works for the signed order. In the common comparison each worker keeps its nominal gap across commands. Origins and individual deviations can differ.

## Exact certificates

Run **python3 -IBS period_clock.py**. The [check](period_clock.py) reads [the archive](streams.json.gz) under both priorities and all three intervention schedules. The cuts come before any difference of schedule. For each command all six give the same constraints.

**Lower bound.** Set $d_u=(1-\epsilon)p_u$. A step between successive receipts contributes a lower bound $d_u$ on date change when followed forward, $-r d_u$ backward. A step following a receipt through a later dispatch to its recipient contributes strictly more than zero. Sum around a closed walk. If it uses a dispatch, the sum of the listed bounds must be strictly negative. For instance the first walk for command 0 gives $2d_8-rd_{21}<0$.

The replay lists four such walks for command 0 and six for command 1. It verifies each step directly and combines the inequalities with positive weights. At the specified root every coefficient of every $d_u$ cancels, contradicting strict negativity. Smaller r only tightens the bounds. The certificates use integer polynomials reduced by the displayed equation. Exact rational endpoint bounds certify the signs of all nonzero expressions.

**Upper bound.** At the root, temporarily allow equal dates along precedence edges. Use the positive $d_u$ in the replay. Starting from zero, raise each date to meet the incoming lower bounds until all inequalities hold, including the backward steps. This gives actual weak dates for every issue and receipt. The command 1 values of $d_u$ also work on command 0.

Now add a small positive multiple of each event's rank in a topological ordering of just the signed precedence edges. All those inequalities become strict and every local gap increases. For any $r>r_*$ the finite set of upper bounds has positive slack before perturbation, so the multiple can be chosen small enough. The replay checks the explicit choice $1/10000$ in its units at $\epsilon=34\%$ on both commands.

These are constraints on a reconstruction from records. They do not measure elapsed seconds, select a physical clock or establish gravity. The feasible control allows arbitrary positive processing and flight intervals consistent with this order. Further conditions on signal speed, origins or repeated apparatus states require further tests.
