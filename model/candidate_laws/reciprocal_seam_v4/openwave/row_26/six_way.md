# Can a source be invisible to every group of five?

**Yes. Each group of five can agree on all its initial readings, yet two observers can see a change after two visits.** Three controls separate the steady central score, wall pressure and total score. This gives a test of which material reading a proposed geometric response follows.

[Exact responses and controls](six_way.json) · [Calculation](six_way.py) · [Checks](test_six_way.py) · [Six-letter detector](six_readings.md) · [Steady measurement](steady_source.md)

## 2a · What the observers compare

Use the [Level 4 guide](six_radii.md) 288–291–290–481–483–480 indexed 0…5, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Prepare before A on 12,34. B serves 01,23,45. Count continuing records including waits. Use equivalent fresh copies, common colours, equal charges and the fixed exterior throughout. These are calculated probabilities of supplied preparations. No selection by success or sampling of the frequencies has been used.

* At launch, each observer reports one colour letter. Compare the [four assignments of two bases](six_readings.md) against the fixed reference. Predict the later changes from these reports alone, withholding the preparation choices.
* On other trials use just one shared basis. After two visits compare the original letters of 288 and 480 at that stop. After three visits compare 290 and 481 on separate trials. No end was replaced and no record was made during flight. The observers can compare these reports later. Joint correlation is not a transmission from 288 to 480 in two visits.
* Use [weighted stops](steady_source.md) on further trials. Read the mean Q of the central scores from the end flags and o from the outer live repeats. Compare the five live prices with the independently predicted profile.

Here the signed parameter t multiplies one of the three unit absolute-sum coefficient lists in the receipt. All entries are changes per unit t. The first two columns give **same-letter probability** changes at a fixed stop. The last two are steady odd-score changes. Round only after combining the recorded fractions.

| Control | 288 with 480, count 2 | 290 with 481, count 3 | Pressure o | Central Q |
|---|---:|---:|---:|---:|
| Fixed pressure | −.02326561 | −.01697329 | 0 | +.02112341 |
| Fixed central score | +.01212949 | +.04167480 | +.00495356 | 0 |
| Mirror-odd | 0 | 0 | 0 | 0 |

The [early comparison](test_six_early.py) checks all pairs using forward integer propagation. At t = 1/2048 against the reference, absolute error below .0000029 on each end match rate or .000004 on each central match rate suffices to resolve both nonzero controls. These are resolution requirements. A direct steady Q by the end flag alone on the first control would need errors below .000000011 per rate. The central live link offers a larger steady change. Its same-letter probability changes by −.02112341/2048 there. The [mirror-odd control](test_six_support.py) remains visible on one side. Its 12 odd probability changes by 5/384 per t after two sweeps and the left ordered score by 5/256 after three.

**Short histories.** One [full six-letter histogram at count 2](six_letters.md) in a single common basis already recovers all fifteen changes. With just the [pair match rates at counts 3 and 5](six_short.md), one shared basis suffices to predict the steady changes of Q and o on this fifteen-parameter family. Through count 4 even all pair rates leave both predictions ambiguous. With the full six-letter launch histogram as well, count 3 suffices. Use independent copies for the two stops. This uses the supplied family to make an inference. The [119-sweep measurement](steady_source.md) checks the steady mean Q for arbitrary inputs without this restriction.

## 1 · How to prepare a change invisible to smaller groups

Let π be any of the fifteen divisions of six holders into three pairs. Write Xπ for the product over its pairs of 3 Swap−I. The change of preparation is Σ tπ Xπ/729, with Σ |tπ| ≤ 1/2048. Any partial trace losing even one holder kills each product because the one-end trace of 3 Swap−I is zero. This proves agreement on every initial proper subsystem, including every initial score and their conserved sum. The pairings are linearly independent since their normalized trace Gram matrix has rank fifteen. Its entries are 8 to the power of the number of loops in the two overlaid matchings, by expansion in eight traceless orthonormal colour matrices with normalized trace.

The [ordered reference](ordered_reference.md) contains more than .034 uniform weight. Allocate 64|tπ| of all trials to each pairing from this reserve. The total can never exceed 1/32. For an allocated trial choose three swap signs s with base probabilities 2/3 for even and 1/3 for odd. Multiply the joint probability by

    1 + sign(tπ) ∏ (3s−1) / 64.

The factors are 2 and −4 with zero mean. These probabilities are normalized and nonnegative. Supply each pair uniformly in its indicated six- or three-dimensional sector. The resulting allocated component is (I + sign(tπ) Xπ/64)/729. Leave the rest of the reference intact. Using independent signs without the multiplier restores the reference. This is a preparation procedure, with no modification to v4 and no assumed spontaneous generation of these correlations.

**Control outside the family.** Place one different letter among five identical ones. Compare the [inner odd marker preparation](six_radii.md) with the dephased mixture. The difference is −J/6 on this six-place stock, where J reverses the positions. It commutes with both layers and has zero diagonal. Every ordinary-basis word therefore agrees at every stop, but the central score differs by 1/6. Even at the ordered reference the perturbation −J/(6·4096) is admissible since the [uniform reserve suffices](test_six_way.py). The same readout misses its score change of 1/24576. A rotated comparison or an independent exchange detector can check this limitation.

## 1 · What can be predicted from the launch alone?

For any single common basis use the product of 3[same letter]−1 on the three pairs. The [response matrix](six_readings.md) has rank ten. In particular, C(uvw) denotes the alternating sum of six pairings across the split uvw and its complement, ordered increasingly on each side. The diagonal change on every word is a determinant of a table of rank at most two. It vanishes for every common basis. These contrasts span the missing five dimensions.

Four fixed assignments of two mutually unbiased bases are necessary **even for either steady slope by itself** on the full fifteen-parameter family. With three mixed settings at most nine coefficients enter. Every single coefficient affects both slopes. With a common setting and up to two useful mixed settings, place each distinguished pair within one side of a three-against-three split. This is possible for incident or disjoint pairs. Its alternating contrast is invisible in all settings. [Exact checks](test_six_target.py) show that each of the ten splits changes both slopes. With four settings the errors in o and Q are at most .04055ε and .25151ε for error ε on each reference-subtracted product mean. With five they fall to .02916ε and .24257ε. These limits concern terminal readings **at launch**.

To reproduce the prediction, let M be the four rows of rational numbers in the receipt. The rows in order give o,m,i,Q. On the operator for each pooled question use the 119-sweep positive weights, then contract with Xπ/729. Each permutation has trace 3 to the power of its cycle count. This gives M exactly. The [independent end replay](test_steady_parity.py) uses the actual match effects and checks three columns. Their Q slopes at age two sweeps are −11/24, +13/24 and −3/16. The corresponding steady slopes are −.169255, +.165095 and +.007610.

The response has rank two even on the common-basis invisible subspace. For changes from the reference,

    5o+2m+i = 0,     Q = o+m+i,
    site changes = (2o, −2o−Q, Q, Q, −2o−Q, 2o).

For the first arm subtract from C024 just enough C034 to cancel o using M. For the second subtract from C024 just enough C025 to cancel Q. For the third use C014−C023. Normalize each by the sum of absolute coefficients. All coefficients in the receipt were calculated from the exchange rule, independent of geometry. Use the same lists for any later geometric test.

These controls use the fewest possible nonzero pairing coefficients within the common-basis invisible family. With five independent coordinates, fix the two responses to (0,1) or (1,0) by scaling. At minimum support the two constraints and the rows fixing zero coefficients must span five dimensions, since a remaining direction could eliminate one more coefficient. For the joint null the corresponding rank is four to leave a nonzero line. [Enumeration](test_six_support.py) over three or two zero coordinates gives minima of ten pairings for either selective control and eight for the joint null.

## 2b · Which geometry would this distinguish?

At the ordered reference each central register has a steady entropy slope βQ, β = 2 ln(2)/3, with Q here the **change per unit t**. Suppose that register gives the physical interior entropy of a surveyed region. Establish saturation of S+ηA ≤ C(V) and admissibility of the two-sided variation at fixed proper volume independently. Then [stationarity](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1026-L1046) predicts a boundary entropy slope of **−0.00976109** on the fixed-pressure arm and zero on the other two. A response proportional only to pressure would instead change on the second arm. A response to the total alone would give zero on all three. A measured nonzero response on the mirror-odd arm would reject the identification using these steady scores alone.

On the [shared chart](slab.md) the [two triangles](opposed_areas.md) have equal area. A difference between their areas therefore misses the predicted **common** contraction on this arm. A fixed ruler that returns both original areas for every input would also miss it. Compare each complete boundary with its own reference at restored proper volume and test the other arms with the same calibration.

That comparison requires determining the same physical region, its volume, complete boundary and admissible variation independently. No area, gravitational field, absolute strength or rest mass is inferred from this calculation. The conserved sum never changes here. The [two-holder question](steady_source.md#2a--does-changing-a-question-change-the-total) supplies a separate test in which it does.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.six_way"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_six_way" "$p.test_six_early" "$p.test_six_support" "$p.test_six_target" "$p.test_six_readings" "$p.test_steady_parity"
~~~
