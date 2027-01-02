# Weighing a stored job by a change of coast

**2a and 2b · OW-26 · conditional prediction.** Two listeners timing the same emissions from a moving load could measure the inertial effect of adding one job without a surveyed displacement, a known projectile or a clock conversion between listeners. The crucial test is whether the loading changes the velocity. If every preparation coasts together the method cannot measure the increment.

[Signed job comparisons](BALLAST.md) · [Conservation premises](FOURTH_PRICE.md) · [Replay](coast_ratio.py)

## What the records fix

Use the bounded Level 202 patch, 1477, placement zero, the 265 seats on low before top-up. Count **additional** jobs n above low on the matched preparations, just before the later pulse and its separate assays. Observers match issues to receipts on their own books. The laboratory supplies the openings, purchases and clearance cuts. No unit of this additional funding escapes to collection. The [signed pulse panel](BALLAST.md) checks the following counts at both priorities.

| n | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 20 | 21 | 22 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Preparations | 1 | 3 | 2 | 4 | 12 | 12 | 12 | 8 | 4 | 221 | 4 |

These 283 preparations include repeats of a purchase, and 209 ways to fill the last seat at 4230 after twenty common grants. The later pulse can take 3, 81, 89 or 91 transfers on those 209 copies. Each should give **the same coast ratio** if the following common pricing applies.

Assume an inertial comparison frame reconstructed on this experiment and additive, conserved four-momentum tables in that frame for every worker, indexed only by holding and next door. Include all housing, memory and support contributions, with fixed offsets across preparations. Take the collector contribution to depend only on its total. Apply the [payment census](FOURTH_PRICE.md#why-the-prices-coincide) separately to each of the four components. It uses actual directed payments, plus the requirement of conservation on the deduced reverse order of purchases. The averaging argument needs no sign condition on the components. Every empty seat gains the same four-vector q on filling, and no door correction remains at holding one. Thus at clearance, before the next pulse,

$$P_n=P_0+nq.$$

Here $P_0$ includes all contributions on low. This result needs no assigned price at intermediate high holdings. Identifying these tables with physical four-momentum and a coherent housing moving with its total velocity are additional premises. Holding the load fixed by an outside support could invalidate both.

## A comparison on two clocks

On fresh copies let L and R receive two authenticated emissions from one point coasting with the housing. Take one straight axis with R on the positive side, and light speed one. Require free collinear coasts, direct signals to fixed flanking listeners, corrected waiting times with stable clock gains and negligible marker impulse. The duration between emissions may vary across preparations. Let $L_n,R_n$ denote the two local reception intervals. For emission separation $(t,x)$ the underlying intervals are $t+x,t-x$. With $P^\pm=E\pm p_x$ this gives

$$r_n=\frac{L_n/R_n}{L_0/R_0}=\frac{1+na}{1+nb},\qquad a=q^+/P_0^+,\qquad b=q^-/P_0^-.$$

Use low, 1350 alone and the twenty regular grants. Let $t_j=(r_j-1)/j$ for $j=1,20$. Solve

$$ b=\frac{t_1-t_{20}}{r_{20}-r_1},\qquad a=t_1+r_1 b,\qquad
 \frac{M_n}{M_0}=\sqrt{(1+na)(1+nb)}.$$

This last equality uses $M^2=P^+P^-$ for a collinear coast. A future causal increment requires $a,b\ge0$. Its own invariant mass divided by $M_0$ is $\sqrt{ab}$, generally different from the gain $M_1/M_0-1$ of the housing. Keep **280 checks**. In particular, predict all copies at 21 and the purchases at 22 before measuring their coasts. For a synthetic control $a=2/30000,b=1/30000$, the predicted ratio at 21 is $30042/30021$. Using the twenty-job result again would fail.

**Limits.** For a comoving increment $a=b$ all ratios equal one, even for a massive increment. Leave the estimate unresolved when corrected interval bounds allow $r_{20}=r_1$. For positive bounded intervals use the smallest numerator and largest denominator, and conversely, to bound each ratio. Propagate the bounds through the formulas and require separation on the held comparisons. A changing relay delay can imitate a velocity change. The [late-pair experiment](STORED_ORDER.md) shows why matching final counts cannot certify the needed timings.

**Without collinearity.** In the low rest frame, take four calibrated fixed directions $d_i$ pointing from the listeners towards the source. Require a direct plane-wave comparison, or bound the error from changing directions. Each interval is proportional to $t+d_i\cdot x$. Compare each listener to the first as above. Each resolved pair determines the two values $a_i=(q^0+d_i\cdot\mathbf q)/M_0$. Four independent rows $(1,d_i)$ determine $q/M_0$ by linear equations. Use the Minkowski norm of $P_n/M_0$ for the mass ratio. With unresolved pairs retain all compatible values. This version needs an independent bearing calibration.

## If different admissions can have different values

The same data give a second test even if the collector distinguishes payers. Assume fixed additive four-vector increments per admission site. This follows componentwise for the cleared endpoints under the [internal price assumptions](PRICE_BOUNDS.md) by the [payment telescoping argument](BALLAST.md#a-displacement-reading-to-reserve). Use the 74 private and support settings. Group admissions as follows.

| Group | Sites |
|---|---|
| Y, Z, D, E respectively | 1350, 1852, 720, 4230 |
| A or B | Twice at 2136 or twice at 1854, then one at 3647 |
| C | 1354 and 720 |
| T | Fifteen at 1475 |

Each group i has unknown projections $a_i,b_i$ relative to low. A measured ratio $r_s$ on groups s gives the linear equation

$$\sum_{i\in s}(a_i-r_s b_i)=r_s-1.$$

Take low and one reading each on Y, Z, A, YZ, YA, ZA, D, YD, B, YB, AC, YAC, ACT, YACT, EACT and EBCT. The letters name groups present, independent of their order. If these sixteen rows have full rank, solve for sixteen projections and predict the other **57 readings** by summing the projections. In particular the last two rows distinguish the two components of the price of the direct job at **4230** if their ratios differ and the earlier groups were resolved. Singular data need separate bounds. The test does not force the inferred group prices to extend to a conserved table on all workers.

Run `python3 -IBS coast_ratio.py`. The replay checks the payment census, grant groups and job totals. All coast intervals and direction examples are synthetic. Free motion, propagation delays, physical current, an absolute scale and gravitational coupling have yet to be established on this panel.
