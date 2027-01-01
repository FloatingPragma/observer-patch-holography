# One comparison determines two entropy slopes

**2a and 2b · OPH-15 and OW-26.** On the twelve-worker tree, seven observers can keep the same joint distribution of their signed books while a registered entropy at Y changes to first order. At each entrance ask **whether position 8 last paid Y**. Under the controls below the frequency of that one bit determines the entropy slope at Y on both placements. A boundary inferred solely from the fixed work survey misses the change.

[Measurements](four_cycles.gz) · [Exact replay](exposure.py) · [Work ruler](../../../experiments/tidal_shape/reply_area/three/SURFACE.md) · [Earlier balance test](../../../experiments/tidal_shape/reply_area/three/closure/README.md)

## What the observers compare

Use the [126 controlled openings](README.md#native-check-and-shorter-windows) per placement, ordinary priority and one unit at a time with clearance. The three preparation labels $(j,a,b)$ give the initial purchases at positions 7, 4 and 10. Position 1 counts the subsequent grants. Compare the last numbered issues immediately before each of the 865 grants in the first complete cycle. The books verify three more identical cycles. The registration tells observers which entries to compare across books. It gives no common elapsed time.

| Placement | X | Y | Position 1 | Position 6 | Position 8 |
|---|---:|---:|---:|---:|---:|
| Level 2 | 38 | 33 | 37 | 0 | 96 |
| Bounded Level 202 | 12 | 5 | 25 | 0 | 14 |

Use one distribution on preparation labels at both placements. Weight the 865 cuts equally within a cycle. The reference weights are $1/126$. Keep these readings fixed at their reference values, separately for each placement.

* The distribution of each pair of preparation labels and, separately, each pair of workers’ signed books during the initial purchases. The joint distribution of labels with books may change.
* The joint distribution of all seven signed books on Y’s branch, positions 3, 6, 7, 8, 9, 10 and 11, through the initial purchases and all four cycles. These payer and payee sequences omit the registration of entrance cuts.
* The complete four-reader last-door table at X, both triple contact frequencies and the three [balances](../../../experiments/tidal_shape/reply_area/three/closure/README.md#what-observer-0-actually-contributes) $C_7,C_3,D$ at observer 0.
* The histogram of observer 0’s last numbered door at the cuts.

Compute the conditional entropy $H$ of Y's last payee given its three neighbours’ last numbered doors **after pooling**. Require equal use of available choices at the reference only. The [earlier result](WEIGHTS.md) requires that equality throughout the family.

For example, openings $(0,0,0)$ and $(0,1,0)$ give identical seven-worker books through all four cycles. At the 865 registered cuts the counts of position 8 last paying Y are 211 and 214 on Level 2, 232 and 229 on bounded Level 202. The timing of the comparison matters.

## A one-bit test

Write $I_i$ for the indicator that neighbour $i$ last paid Y, using chart positions $i=0,6,8$. A contact is marked when either end last paid the other. No two neighbours last paid one another in both directions. Thus the number marked is $C=1+\sum_i I_i$. The sum $Q$ of pair frequencies and the triple frequency $V$ satisfy

$$
Q=\mathbb E\binom C2=\sum_i\mathbb E I_i+V.
$$

The controls fix $V$, $\mathbb E I_0$ and $\mathbb E I_6$. Put $p=\mathbb E I_8$ and $L=\ln(3/2)$. The [available-choice bound](../../../experiments/tidal_shape/reply_area/four/turns/ENTROPY.md) therefore gives

$$
H+Lp\le H_0+Lp_0,\qquad H'=-L p'
$$

on every differentiable two-sided variation through the reference. The replay checks saturation there. The derivative follows by taking a local maximum, as in the [stationarity lemma](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L37-L52).

**Which comparison makes the two placements agree?** Temporarily drop the histogram control in the last bullet. Write $s_\ell$ for the frequency of observer 0 last paying Y at the cuts on placement $\ell$. Changes from the reference obey

$$
\Delta s_{202}=0,\qquad
\Delta Q_2-\Delta Q_{202}=-\frac25\Delta s_2.
$$

Use one row of 126 counts for each fixed statistic, including each bin of a distribution. Before the final control the exact rank is 98. Appending the $s_{202}$ row and the row for $5(Q_2-Q_{202})+2s_2$ leaves 98, proving both relations. Appending the two $Q$ rows instead raises the rank to 100. Thus the two entropy slopes can vary independently since the reference has all weights positive.

The entropy slopes agree exactly when $s'_2=0$. Just **one more frequency**, how often observer 0 last paid 33 on Level 2, controls their difference. Holding that frequency fixed restores the full histogram control, since at each placement the remaining two counts have known sum and fixed balance $D$. The rank becomes 99. Now the changes in $Q$, and therefore in $p$, agree across placements. This uses common preparation weights. It needs no postulated translation between clocks.

## A nonzero measured direction

In [the replay](exposure.py) the fourteen rows of `TOP` give the first two rows and columns of fourteen $3\times3$ tables. Complete each to zero row and column sums. Their entries $x_{jab}$ sum to zero over each index separately, with maximum absolute entry 17. Use weights $(1+t x_{jab})/126$ for $|t|<1/17$. This direction was selected after reading the archive. The replay checks every control by exact counts.

Take 18 copies of each cycle at reference and change the multiplicities to $18\pm x_{jab}$. These are weighted comparisons of existing records. Both give $18\cdot108990=1\,961\,820$ cuts per placement. The positive change gives **42 more cuts** with the last issue at 96 pointing to 33, and 42 more at 14 pointing to 5. The negative change gives 42 fewer. Thus at zero

$$
p'=\frac{42}{108990}=\frac1{2595},\qquad
H'_Y=-\frac{\ln(3/2)}{2595},\qquad H'_X=0.
$$

The finite entropy changes also have opposite signs. Let $n_i$ be a reference joint count at Y with one copy per cycle and $d_i$ its signed edit. Multiply the conditional entropy deficit by the total number of cuts. By the chain rule it is bounded by the total scaled joint relative entropy from reference. Using $\ln x\le x-1$ bounds this by $\sum_i d_i^2/(18n_i)<1$ on either placement, summing over supported entries. The linear term has magnitude $42L>1$. Hence $H_Y(-1/18)>H_Y(0)>H_Y(1/18)$.

## What this excludes

The replay also checks the [separately paid ruler](../../../experiments/tidal_shape/reply_area/three/README.md#from-two-books-to-six-predictions). On this fixed tree any cleared purchase restoring the doors satisfies the same equation $(3I-T)m=f$ for full turns $m$, adjacency $T$ and purchase $f$. The matrix is invertible because each component has an outlet. Changing the preparation weights leaves this ruler, its volume and every boundary determined by it unchanged. The registered triple frequency stays fixed too. The other contact frequencies may depart from the paid minors.

If this conditional entropy alone is the bulk term and the displayed variation is admitted at fixed proper volume, stationarity with positive gain $\eta$ requires $A'=L/(2595\eta)$ at Y. A work-only boundary gives zero for every gain. This is the [blind transfer test](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L90-L107). The bit predicts a required response under those premises. Identifying a proper boundary, the full bulk entropy and a physical source variation remains open. The result concerns these supplied ensembles and makes no change to a row grade.

Run `python3 -IBS exposure.py` here.
