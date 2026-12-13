# Can a swap separate the two prices in a pair?

**Only for an energy term that follows the local exchange clock.** A and H swap their complete contents before or after a wait. With equal clock settings the two orders give identical phases. With H's exchange rate halved, a separate pair of dimers predicts **1.01671 to 1.02023** radians per reference exposure on a withheld comparison. The orders give **1.01807 to 1.01897**. A constant per load on the common wait remains invisible. The experiment distinguishes two ways an energy could enter a clock. It leaves the free electron mass open.

[Swap and phase counters](weak_differential.py) · [Independent routing and sign checks](test_weak_differential.py) · [Pair threshold](WEAK_THRESHOLD.md)

## Two orders on one contact

Use A 1553752664 port 0 and H 1553752688 port 3 on booking 79044661257994, `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Use the same [supports, two six-double blanks and three services](WEAK_THRESHOLD.md#one-contact-and-two-zero-readings). The archive supplies the contacts. The coherent instruments and detector counts are new calculations on replicas.

Prepare the 13-load product at A and its 11-load partner at H. Independently select the internal levels $s,t$ from the angular doublet $k=5-\sqrt{10}/2$, the port doublet $r=(5-\sqrt5)/2$ and the uniform quartet 0. Keep both coin outcomes at each service and every failed start. A selected order has the [pair probability](WEAK_THRESHOLD.md#what-is-minimized) $p_s p_t/8$. The labels $s,t$ travel with their stocks.

Keep the charged last order L,U, or on separate copies keep the neutral order U,L. Here U and L mean upper and lower. The last choice interchanges U and L in the output at each end. The intermediate singlet changes sign under the interchange, and both uniform projections give the same amplitude. This leaves the probabilities and internal levels unchanged. With initial AH circulation $b$ in thirds, the outward readings at A during the two waits are

| Order selected at birth | A and H charges before swap | Late swap | Early swap |
|---|---|---:|---:|
| Charged | $-7e,-5e$ | $b-3$ | $b+3$ |
| Neutral | $-6e,-6e$ | $b$ | $b$ |

Use a coherent pointer for late and early. In either history exchange [all twelve corresponding slots](WEAK_CROSSING.md#reading-the-current-without-selecting-arrivals). For each pair bring the slots to the physical mouths, use the signed swap, and undo the local permutations. A slot change writes the received charge minus the departing charge. Summing all twelve replaces A's charge by H's for every word. The code checks the elementary writes and both charge and load sums on every one of the 83,160 assignments at either end. The two histories finish with the same material, collars and electric records. Hold faces and other services fixed, with no free evolution during routing. Supply matched routing phases and retain no order mark.

## Which sign does the pointer read?

On separate copies read the two pointer quadratures in the order late, early. They give the real and imaginary parts of $\langle\text{late}|\text{early}\rangle$. Let $T$ be the common neutral dimer exposure, $g_A,g_H$ the exchange exposures per reference exposure and $\delta=g_A-g_H$. The late history waits with $s$ at A and $t$ at H. The early history waits with $t$ at A and $s$ at H. For stationary columns the phase divided by $T$ is
$$
\Phi_{st}=(s-t)\delta + F,\qquad
F=\frac{(b-3)^2-(b+3)^2}{36}=-b/3
$$
for the charged order. The neutral order has $F=0$. The calculation evolves both columns with all thirty internal exchanges and contracts the two final histories. The independent test builds both pointer amplitudes from the prices and measures the two Pauli matrices.

For calibration, use three separate banks of neutral dimers, one on the reference setting and one on each local setting. Compare odd against even on identical waits near $1/24$ and 2. On further copies use the preparation clock with $(k,0),(r,0),(0,0),(k,k)$ at unit gain and $b=0$. Subtract the $(0,0)$ link price. The resulting intervals for $k,r$ are 3.41726 to 3.42081 and 1.38034 to 1.38383. Multiply their difference by the independently measured $\delta$ to predict the swap slope. No swap result enters that prediction.

| A and H gains | Dimer difference | Prediction for $\Phi_{kr}$ | Measured $\Phi_{kr}$ |
|---|---:|---:|---:|
| 1 and 1 | −.00000029 to .00000034 | −.00000060 to .00000069 | −.00045 to .00045 |
| 1 and ½ | .49999973 to .50000029 | 1.01671 to 1.02023 | 1.01807 to 1.01897 |

At the second setting the reversed comparison gives −1.01887 to −1.01797. Independently divide $\Phi_{st}-\Phi_{ss}$ by the corresponding measured gap. The three intervals are .49874 to .50137 for $k,r$, .49934 to .50056 for $k,0$ and .49850 to .50136 for $r,0$. The code also checks each reversed pair.

## What would identify the addition?

Suppose the two stationary excesses $E_{13,k},E_{11,k}$ above the local blanks multiply the **entire** respective measured durations in the action. Assume identical chambers, additive prices and independent subtraction of link, support and controller contributions. The measured sum $\Sigma_k$ and the corrected order phase then imply
$$
E_{13,k}=\frac12\left(\Sigma_k+\frac{\Phi_{kk}-F}{\delta}\right).
$$
A difference interval containing zero stops this inverse. At gains 1 and ½ the pair sum is taken from the independent unit-gain preparation bank, 6.83638 to 6.83945. The equal-level slope at zero bias is −.00053 to .00042. On the stated local action assumption the addition is **3.41766 to 3.42014** exchange units. The same formula would apply to proper durations with an independent [proper-time action](../../../../../../Lean/Geometry/ProperTimeInternalAction.lean#L366) on the same histories. A change of exposure by the controller establishes no such identification.

Three controls distinguish possible causes of this phase.

* Adding $1/4$ per load on the **common** wait adds $24/4$ to both histories. All order probabilities are unchanged. Changing the dwell law to add $1/4$ per load on **each local exposure** contributes $2(1/4)\delta$ instead. For $k,k$ the charged slope is .24948 to .25043 and the neutral slope is .24952 to .25047. The conditional charged inverse rises to 3.66767 to 3.67015. Both laws preserve the labels and routing.
* With the original law the [closed circulation](WEAK_THRESHOLD.md#can-the-field-do-zero-work) at $b=+3/2$ gives −.50047 to −.49952. Reversing it gives .49953 to .50047. The neutral test at positive bias gives −.00048 to .00047. Ignoring the link moves the inferred addition by about half a unit. Subtracting separate charged measurements with both exchanges parked restores it to 3.41725 to 3.42070 across both signs. Copying the intermediate AH flux destroys charged interference entirely while preserving the neutral result.
* At equal gains supply a phase of $-0.1T$ on A's angular line alone, erasing the selection coherently. The three apparent clock differences are .04876 to .04938, .02905 to .02951 and −.00051 to .00047 in the same order as above. No single timing change accounts for all three.

## What can a passive source do?

Consider any external listener or source interacting during the wait only through the two owners' total charges and the field, with no exchange of stocks with the exterior and no change of internal rates. Fix the charge order. Within each history those totals are identical across all nine choices of levels. The internal evolution factors from the external evolution because every internal swap preserves the totals. At recombination the external overlap therefore multiplies every pointer coherence by the same complex number at that wait. This includes an unread external record by retaining it in the overlap. If the overlap vanishes, there is no timing reading. Otherwise the ratio to the equal-level coherence cancels it. At equal gains the ratio is one for every level pair.

Thus a shift on a nearby detector need not shift the transported clock. The [two material lines](../../row_27/phase_source/stationary/dispersion/NOTE.md) show unequal fractional shifts on a different preparation. A coupling that changes the internal dynamics of this pair would require a new comparison with the three calibrated transitions. The common per-load ambiguity survives the present controls.

Use seed 79044661258035 and $2^{51}$ simulated starts per quadrature. Each triple records failures, minus and plus. The [neutral phase decoder](WEAK_PAIR.md#reproduction-and-uncertainty) uses binary radius $\sqrt{\log(8192/.01)/(2n)}+10^{-9}$ for $n$ accepted copies. The sixty-projector bound plus the largest tested differential correction is below 61, so the first exposure resolves the phase branch. Take interval extrema for differences, products and divisions. Fewer than 4,096 binary means give simultaneous 99% sampling coverage, conditional on the supplied settings and exposure transfer.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.weak_differential"
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_differential.py
~~~
