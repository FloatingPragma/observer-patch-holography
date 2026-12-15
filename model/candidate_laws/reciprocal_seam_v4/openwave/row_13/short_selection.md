# Can two sweeps of local costs point to a persistent group?

**Yes on the ten-holder signed guide.** Choose the initial amplitudes using only the first eight visits of the duration meter. At any later count the three charge groups can all pass their exchange tests together while rejecting every contiguous division into colour singlets. This happens on at least 4.1% of N attempts and .78% of P attempts. The proof allows arbitrary interference from the other lines. A second cheap preparation fails the independent check that makes the prediction possible.

[Recorded probabilities](short_selection.json) · [Preparation and simulation](short_selection.py) · [Exact scalar checks](test_short_selection.py)

## 2a · Choose the launch before checking the return

Use the [mobile nine](../row_14/mobile_charge.md) on 1557806147 through 1557806862 with the companion parked at 1557806145. The [receipt](short_selection.json) names all ten observers. Level 202 radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the contacts and priorities. The preparations and instruments are simulated follow-ups. Keep the exterior fixed, faces parked, every exchange and electric write live on the path. Start just before A and compare continuing records including waits, four per sweep.

In the signed sector of 2,520 layouts and five colour directions use the pre-visit sum of squared electric cuts in thirds divided by 108 plus π/2 times each active odd exchange frequency on fresh copies. Omit the constant parked term. With Hᵢ the corresponding visit observable and Uᵢ the free prefix of length i, target small values of

    (1/2) Σᵢ Uᵢ† Hᵢ Uᵢ,       i = 0,…,7.

Use the two lowest trial directions returned by a sparse Hermitian solver. No frequency, return overlap, charge profile or tag test enters that objective. The two proposals respectively have uniform and zero-sum amplitudes over the possible vacancy positions among neutral slots at fixed electric layout. Project onto those sectors explicitly to remove numerical error below 10⁻⁷ in norm. Supply these two coherent preparations separately. The result needs the recorded comparisons below, with no claim that the solver certified a global minimum. The earlier long-delay results were known when choosing this experiment.

| First and second four-count costs, radians | Selected trial | Control |
|---|---:|---:|
| N | 2.14436, 2.07386 | 2.36266, 2.28691 |
| P | 2.03987, 1.97846 | 2.25763, 2.21443 |

All four preparations beat the independent determinant divisions on both sweeps ([N](mobile_nine.md), [P](../row_14/positive_split.md)). Each already passes the joint tag and no-cut question at launch with probability above .25. Neither observation alone identifies the persistent component.

## One independent check gives bounds at every age

On separate copies compare the prepared guide against the [second N or first P stationary line](../row_14/mobile_charge.md#verification-of-the-finite-comparison), selected after inspection. Measure the odd exchange of the entire registers including writes. This is a supplied reference and [coherent comparison](band_cost.md). The odd rates are .112405 and .126897 for the respective preparations. Twice this rate subtracted from one gives squared overlap **p>.775 N and p>.746 P**. It is unchanged if both copies evolve freely for equal durations.

On the controls the odd rate is exactly one half. Every exchange transports the neutral slots or permutes their labels while the field ignores that permutation. Uniform amplitudes and their orthogonal complement therefore remain distinct at every visit. Both low lines lie entirely in the uniform sector. The control excludes the inference of overlap from cheap early costs. It may sustain other correlations.

On fresh launches stop once, at any chosen count. Use the [two singlet questions](singlet_cuts.md). A gap division needs two nonempty contiguous singlets on opposite sides of the vacancy. The broader cut question includes division even between occupied neighbours. For the tags require each consecutive occupied triple to carry two positives with even exchange sign, leaving a charge order of (+2,−1,−1) on N or (+2,+2,−1) on P up to permutation, in thirds of e. The pair signs reject a division into two alternating colour triples. Weak end members still matter.

| Terminal probability lower bound | N | P |
|---|---:|---:|
| Reject gap division | .642 | .611 |
| Also pass all three tags | .124 | .0382 |
| Reject every cut | .196 | .193 |
| Also pass all three tags | .041 | .0078 |

For each question the reference passes with probability q, measured at each of the four offsets. Further whole sweeps change only its phase. If the tested preparation passes with probability r, splitting its overlap with the reference over pass and fail gives

    √p ≤ √(qr) + √((1−q)(1−r)).
    For p+q>1,   r ≥ [√(pq) − √((1−p)(1−q))]².

The bound increases with both p and q. The rational checks use the recorded rates including absolute error .00005 on each copy sign and each reference probability, covering rounding, numerical propagation, the [line calibration](free_pair_gap.md#numerical-scope) and readout. The cost checks allow the same error on each active odd rate and each pre-visit sum of squares. In the receipt divide readings by one billion. Endpoint columns give trial, control and the two reference lines. Copy rows give reference index and columns give trial and control.

This result requires repeatable supplied amplitudes and unchanged free gates. It shows persistence of a measurable component with tails. It gives no guarantee for a history of repeated sharp location measurements. The measured early cost need not remain low. A mechanical breakup energy, identification of either baryon and transfer to the [opened twelve-holder release](span_window.md) remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.short_selection"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_short_selection"
~~~
