# Do two donors give twice the variance?

**2a and 2b · Bounded Level 202, opening 1486.** Observer 19 counts its new receipts from 8 between release and clearance. Give one grant each to 10 and 3 together. Accounting for the doors turned by the first donor predicts **2,040 of 2,040 new paired readings**. Adding the two separate responses from the same starting doors misses 360.

## What was measured

The [two preparations](PAYMENTS.md) give two cycles of 1,040 single grants to 10. Together they cover every possible cleared door report once. The laboratory identifies admissions and clearance. Each receipt advances 19's own clock. No elapsed duration is assumed.

Read $X(h)$, the count at 19 on a single grant to 10 starting at report $h$, from the [original books](cycles.json.gz). Predict $Y(h)$ for a single grant to 3 by legal serial payments through clearance. Let $T_u$ [update the report](../phase_marks/DOORS.md) after a unit at $u$.

By [order independence of totals](../../RULE.md#1--substrate-and-local-transition), the simultaneous count is

$$
Z(h)=X(h)+Y(T_{10}h)=Y(h)+X(T_3h).
$$

Each ordering is a legal way to settle the combined funding. This attributes counts for the calculation only. Individual receipts carry no donor identity.

We fixed the table of $Y,Z$ before collecting the [follow-up books](joint.json.gz). At every clearance on the single-grant cycles, fork the same full history twice. Fund 3 alone on one copy and 3 and 10 simultaneously on the other. The parent continues with 10 alone. Here are the matches per intake priority.

| Reading at 19 | Prediction | Separate starts $X(h)+Y(h)$ |
|---|---:|---:|
| Grant to 3 alone, new | 2,080/2,080 | — |
| Pair, previously seen reports | 40/40 | 34/40 |
| Pair, new reports | 2,040/2,040 | 1,680/2,040 |

The original 40 pair starts were known during design. Across all reports the separate-response control predicts zero in 183 cases and two in 183 cases where 19 records one. Both intake priorities and both worker traversals agree on the counts.

## Where quadrature fails

Weight the 2,080 reports equally. Either grant permutes them, so this distribution is stationary. For $(X(h),Y(T_{10}h))$ the counts of 00, 10, 01 and 11 are respectively 1,456, 192, 432 and 0. The marginal probabilities are $p=6/65$ and $q=27/130$. The covariance is $-pq=-81/4225$. Independent starts would give variance $p(1-p)+q(1-q)=4197/16900$. The shared start gives $(p+q)(1-p-q)=21/100$.

Even for **two grants to 10**, successive single releases never both reach 19, including across wraparound. The observed variance over starting reports grows from $354/4225$ to $636/4225$ instead of doubling to $708/4225$.

## Every fixed weighted count returns to zero variance

After 1,040 grants at 10 every cleared report returns. Each worker $i$ has made some number $t_i$ of complete turns, paying each numbered door exactly $t_i$ times. Balance gives
$$
(3I-A)t=1040\,e_{10},
$$
where $A$ is working adjacency. A nonzero homogeneous solution would attain its largest absolute value and propagate it to every neighbour, contradicting the zero value at collection. In site order $(19,8,21,38,23,10,3,40)$ the unique solution is $(32,96,63,93,216,483,193,72)$. Both measured cycles confirm all 24 counts. Every fixed weighted sum of directed counts therefore has **zero variance** over starting reports for this dose, even under unequal weights on the reports.

This excludes a positive variance proportional to dose through 1,040 for these counts. Selecting entries by order, varying donor locations or changing the funding distribution asks a different question. For example [early and late admissions](../../experiments/cut_variance/source_telemetry/held_work/source_amplitude/scale_transfer/radial_prediction/README.md) do realize quadrature under an imposed exposure. For OW-19 the [profile theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/CollarPremiseDerivation.lean) still needs a physically identified source with common variance per unit ordinary mass, zero cross covariance and independently measured radial spacing. A grant has no established conversion to that mass.

## Reproduce

Run **python3 -IBS grants.py --predict** with the original data alone. In lexicographic order of the two [door sums](../phase_marks/DOORS.md), append the two bytes $Y(h),Z(h)$ for each report. The 4,160 bytes have SHA-256 `c87cfc232af357d429bfc2a602840a84b32406c8dc10473e6f01466b5b73c60e` under each priority. This was a local freeze. The comparison had no prior public registration.

Run **python3 -IBS grants.py** to [check](grants.py) both ends, local balances, final doors and every predicted count. Run **python3 -IB acquire_grants.py** with NumPy and a C compiler to [repeat the acquisition](acquire_grants.py) and check the archive byte for byte after decompression.
