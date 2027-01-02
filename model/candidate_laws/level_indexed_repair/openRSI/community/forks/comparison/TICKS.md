# Which entries can count as ticks at 33 and 38?

**2a and 2b · Clock calibration on the [seven surveys](SEVEN.md).** Suppose each observer uses the same signed direction table for its local readings and its survey. Then the shared signals can agree if their two clocks assign equal totals to the closed comparison. Both observers can implement this with strictly positive local increments. At whole cycles **every additive clock in the family below that works reduces to two shared payment counts**. Within a cycle one extra difference can matter. Two consecutive intervals in the recorded I preparation isolate it.

This is a conditional answer about measured turns, local counters and their proposed frequency conversion. The two observers never read a common time. A proper time interpretation, the angular instrument and transparent transfer remain to be established independently.

## From directions to a clock test

For the same settled Level 2 release with 14 million at 58, use the seven supplied funding schedules and one vote per cleared trial. Match shared payments by directed ordinal. Set $A=33$, $B=38$. A turn is three issues on the observer's own book. Denote the ratio of turns $n_B/n_A$ over a closed comparison by $r$. For $j=96,0,35,37$ let $r_j$ be the return fraction for calls to that worker. These are measured counts. The [local scores](PROJECTION.md) give separate predictions of $r$ before comparing the two turn totals.

Allow incoming bearings to change with each survey. If the local and survey angles coincide in the [signed direction calibration](PROJECTION.md#a-changing-local-sky-under-the-signed-calibration), opposite shared rays and transparent transfer require $b/a=r$ for the multipliers taking counts per local turn to frequencies. Conversely this gives a fit by rotations. Write $\tau_A=1/a$ and $\tau_B=1/b$ for mean ticks per turn. Then
$$
 \tau_A=r\tau_B,\qquad n_A\tau_A=n_B\tau_B .
$$
Giving each turn one tick fails. Giving each incoming payment one tick, excluding laboratory grants, gives $(r_{96}+r_0+r)/3$ for $b/a$. This also differs from $r$ at all seven settings. [Different assumptions on bearings and propagation](BEND.md) allow either clock.

## What every fixed additive rule predicts

Assign fixed nonnegative increments for each receiver, separately for each kind of local entry. An outgoing issue can have a different price at each door. Denote the sum of those three prices by $o_A$ or $o_B$. Incoming prices at A are $u_{96},u_0,u_B$ and a grant costs $g$. At B incoming prices are $v_{35},v_{37},v_A$. There are no grants there. Keep all these numbers unchanged across the preparations. Allow an overall choice of units, with positive tick totals on both sides. Costs depending on previous entries or on the clock reading itself lie outside this test.

Every issue uses one receipt or grant on this serial protocol. One A turn calls B once. One B turn pays A once. Thus
$$
 \begin{aligned}
 \tau_A&=o_A+3g+(u_{96}-g)r_{96}+(u_0-g)r_0+(u_B-g)r,\\
 \tau_B&=o_B+v_A/r+v_{35}y+v_{37}(3-y-1/r),\qquad y=r_{35}=144/329 .
 \end{aligned}
$$
Here the last term uses $1/r+r_{35}+r_{37}=3$. Subtract $r\tau_B$ from $\tau_A$. The difference is linear in $(1,r_{96},r,r_0)$. The rows at A47, D47, F and G have determinant
$$
 -1130007112270001/1456547682350828834058240\ne0.
$$
The rates are exact, so equality at these four forces all coefficients to vanish. It follows that
$$
 \begin{aligned}
 u_{96}=u_0&=g,\\
 \kappa=o_A+3g&=v_A-v_{37},\\
 \lambda=u_B-g&=o_B+y v_{35}+(3-y)v_{37}.
 \end{aligned}
$$
These conditions suffice at H, I and J and throughout the same balance family with $y$ fixed. Both $\kappa,\lambda$ are nonnegative. The total on either clock is
$$
                     \kappa n_A+\lambda n_B .
$$
The two counts are respectively the payments from A to B and from B to A. Counting both copies of a payment would duplicate a shared event. Equivalent totals leave the two weights free. No claim about the accuracy of inferring prices from rounded data follows from the small nonzero determinant.

## A shorter comparison on the same books

On schedule I count calls from 33 into 38 from one. Calls 4, 13 and 22 end in losses through 37. At each cut A has just used door 38, B has used door 37 and the trial has cleared. Between two such cuts each book contains whole turns. Write $N_A,N_B$ for their local numbers and $R_{35},R_{37}$ for payments to B from the two exterior workers. The same balance proof now gives
$$
 T_A=\kappa N_A+\lambda N_B,\qquad
 T_B-T_A=(v_{35}-v_{37})(R_{35}-yN_B).
$$
In fact B receives $N_A$ payments from A and $R_{35}+R_{37}=3N_B-N_A$. No assumption about equal return rates in subintervals is needed.

| Calls at the two cuts | A turns | B turns | From 35 | From 37 | $R_{35}-yN_B$ |
|---|---:|---:|---:|---:|---:|
| 4 to 13 | 9 | 4 | 2 | 1 | $82/329$ |
| 13 to 22 | 9 | 4 | 1 | 2 | $-247/329$ |

The [replay](seven.py) identifies these intervals after acquisition by the closing door of each call from 33. Within each interval every B turn sends one payment to each exterior worker. A missing return from that worker ends the call. The table follows directly from the matched words at both receipt priorities.

A gives equal totals. B's first total minus its second is exactly $v_{35}-v_{37}$. Even if the two observers only compare the **ratio** of the two intervals, transferring that ratio would force $v_{35}=v_{37}$. This extra comparison is a possible physical requirement. Agreement of the seven long averages alone does not imply it.

* For a positive example, count one for every local issue, receipt and grant, with six extra for each incoming payment on the shared link. Then $\kappa=\lambda=6$ and both observers count 78 in each interval.
* For a control, at B raise the price of a receipt from 35 from one to two and lower the total issue price per turn from three to $3-y$, split equally across its doors. All entries still have positive prices. The seven long comparisons are unchanged. B now gives $78+82/329$ and $78-247/329$.

These are two explicit counters applied to the same records. An independent measurement of the ratio over these same three cuts could decide between them. Neither counter measures propagation time by construction.
