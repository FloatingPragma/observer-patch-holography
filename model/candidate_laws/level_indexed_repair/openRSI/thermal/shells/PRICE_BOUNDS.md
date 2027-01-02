# How unequal can two job values be?

**2a and 2b · OW-26 · bounded Level 202 opening 1477.** Ignore all valuations at collection. Even so, if a spare unit has nonnegative value at each worker, the extra job at 1350 is worth between **0.693 and 1.436 times** the one at 1852 whenever the latter has positive value. Equality of their values remains possible. The same signed records allow either ordering.

[Signed census and assumptions](FOURTH_PRICE.md) · [Integer bounds](price_bounds.py) · [Two private jobs](THIRD_GRANT.md)

### What the comparisons measure

Use the original low purchase on 265 loads and the post-top-up census at both intake priorities. Each worker orders payments on its own receipt clock. Keep the additive local tables $E_u(m,d)$ for holding m and next door d, fixed across the tested purchases. Require conservation on internal payments. Matching repeated payments in the census gives every worker a single increment $w_u=E_u(2,d)-E_u(1,d)$ independent of d. The separate blank assay pays into every empty seat. At the opening door its zero-to-one gain therefore also equals $w_u$.

Compare two **private** additions at 1350 and 1852. Neither changes its door. Separately compare admitting a single extra unit to a full donor, 1739 or 1574, just before it pays. This second comparison concerns an input. After a transfer the remaining door changes can carry value. Even with the same filled seats, the total value retained can then differ.

| Valuation condition | Ratio | Minimum | Maximum | Variation | Payers or workers giving the extrema |
|---|---|---:|---:|---:|---|
| Internal only | 1350 / 1852 | 0.69312329 | 1.43507363 | 0.11543353 | 6305, 334 |
| Nonnegative exits | 1350 / 1852 | 0.71927047 | 1.39816401 | 0.10400261 | 6305, 334 |
| Internal only | 1739 / 1574 | 0.43362385 | 2.29290400 | 0.25303803 | 1689, 6303 |
| Nonnegative exits | 1739 / 1574 | 0.45851145 | 2.14876204 | 0.23500891 | 1689, 6303 |

Every decimal in the table is rounded **down**. Add $10^{-8}$ for an upper bound on that entry. Variation times the range of boundary prices bounds the absolute difference in the two values. A common positive price scale cancels. No physical unit of energy or inertia has been measured.

### Which alternatives survive?

At a worker whose three doors are internal, summing the payment equations around a turn gives $3w_u=\sum_{v\sim u} w_v$. Use either of two boundaries.

* **Internal only.** Stop at the 326 workers with at least one collection door. Give their increments arbitrary nonnegative values. The other 6,100 workers form a connected region touching 322 of them. This test requires no price or conservation rule for a payment into collection.
* **Nonnegative exits.** Let the value spent at each of the 430 collection doors be arbitrary and nonnegative, allowing different values by payer and door. Average over all three doors at every worker, counting the exits with multiplicity. This adds a sign condition on the outgoing decrement. Positivity of the stock increment alone does not give it.

Let $\mu_u$ be the probability distribution on the boundary found by repeatedly choosing one of the three doors uniformly and stopping at the boundary. This computes the harmonic weights of the observed graph. The actual payments cycle deterministically. Every worker can reach the boundary, so the averaging equation has the unique solution $w_u=\mu_u\cdot b$ for boundary values b.

For sites Y and Z the ratio is a weighted average of $\mu_Y(i)/\mu_Z(i)$ with weights proportional to $\mu_Z(i)b_i$. The extrema follow by putting all value on one boundary entry. Doors of the same payer leading to collection have identical coefficients, so averaging their prices leaves these bounds sharp. The difference satisfies

$$
|w_Y-w_Z|\le \tau(\max b-\min b),\qquad
\tau=\tfrac12\sum_i|\mu_Y(i)-\mu_Z(i)|.
$$

These choices really do fit every internal payment. Use $E_u(m,d)=m w_u+P_u(d)$ and set $P_u(d+1)-P_u(d)=w_u-w_v$ at each internal door to v. At a collection door use the chosen exit price in place of $w_v$, or in the internal test choose the missing differences to close the turn. Hence further internal payment orders alone cannot prove equal value. Dropping positivity even allows arbitrary signed ratios.

### A matched input test

In the internal comparison let $p_+$ and $p_-$ be the positive and negative parts of $\mu_Y-\mu_Z$, each divided by $\tau$. On independent copies compare buying at Y with buying at Z. In a fraction $\tau$ of the copies also buy a unit at a full boundary worker, sampled from $p_-$ on the Y arm and $p_+$ on the Z arm. Use the same tables at both purchases. The expected values admitted before spending now agree for **every** boundary price vector, even a signed one. For the two private jobs this costs about 11.54 additional admissions per hundred copies on each arm.

The reader verifies that every boundary worker starts full and lies outside the load array. For a finite approximation draw one uniform ticket in $10^{22}$ on each arm. Use the negative and positive parts of the difference of the two integer columns below as ticket counts for the two extra purchases, respectively. Unassigned tickets give no extra purchase. The approximate columns then match exactly. The remaining mean input mismatch is below $1.4\times10^{-18}\max_i |b_i|$ from the two residual bounds. The ticket distribution is a proposed laboratory choice.

The exact rate is minimal among nonnegative additions to the two inputs from full workers. Uniform pricing forces equal expected extra counts, say m. The extra boundary measures have mass m each, so the positive part of their difference has mass at most m. Matching all prices requires that difference to cancel $\mu_Y-\mu_Z$. This test matches a mean input only. The compensating purchases can move the energy. A subsequent recoil comparison must account for that motion, the changed supports and any door energy. A ratio outside the applicable interval on an independently calibrated [inertial test](HELD_RECOIL.md) would challenge the proposed identification of these prices with inertia.

### Integer check

Run **python3 -IBS fourth_price.py** for the signed premises and **python3 -IBS price_bounds.py** for the two comparisons. The second reader uses the [same contact dictionary](RADIAL.md). With interior matrix $A=3I-\mathrm{adjacency}$ and boundary incidence B, the exact column is $B^T A^{-1}e_u$. For a trial integer vector z, set $S=10^{22}$ and $r=S e_u-Az$. The $\ell^1$ error in $B^Tz/S$ is at most $\|r\|_1/S$ because each column of $B^T A^{-1}$ is a probability distribution. The eight residual norms are below 7,000. Integer inequalities check the extremizing labels, the ratio intervals and the variation. The iterative search for z needs no floating-point convergence assumption.
