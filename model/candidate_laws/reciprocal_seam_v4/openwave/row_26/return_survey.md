# Can 290 detect a six-letter entropy change at the survey reference?

**Yes, for specified changes to the preparation.** The other five holders can check the prediction by contributing their letters on fresh copies. Even the entire distribution on any five holders stays fixed at its original value. This leaves the local scores and the tetrahedron from the four interior reports unchanged. The entropy of all six reported letters changes to first order.

[Checks on every word](test_return_survey.py) · [Return protocol](return_modes.md) · [Mixture weights and inverses](return_modes.json) · [Survey preparation](survey_kernel.md)

## 2a · Two separate measurements

Use the six holders 288–291–290–481–483–480 of Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the exterior fixed and the six charges equal. B serves 01,23,45 and A serves 12,34. A and B in the table name the next visit and the matching pair of preparations under `controls` in the receipt. These are calculated follow-ups. Each holder counts continuing records including waits.

* On one batch record all six ordered letters at the chosen launch. Use the ordinary colour basis. In a second test choose any of the four common bases uniformly and pool the 729 words **before** computing entropy. This discards the setting in that statistic.
* On separate copies 290 asks the [31-ray question](history_entropy.md#an-optional-local-averaging-instrument) twice. Retain three times the probability of two yes answers. Use delays 1,2,3,4,6,7 from A or 1 through 6 from B. Subtract the return rates of the unaltered reference.

The reference is the full survey mixture, including its 186 common rotations. It need not be permutation invariant. The calculation propagates all six slots of its three selected modes and the uniform term, checks every word probability, and recovers the independent four-holder tables by summing over the ends. The minimum reference probability over all settings exceeds .00000356.

## 1 · A positive family with all proper marginals fixed

For the selected control pair normalize its two count vectors. Draw the indicated tensor product, using one random common permutation of colour names on each copy. Let D(w) be the first word probability less the second. For example, under B the two divisors are both 1367. D sums to zero. Summing over **any one** of the six letters gives zero entry by entry, verified by integer arithmetic.

Use only .0025 of the survey's uniform reserve. In that part replace its conditional probabilities by

    1/729 + t D(w)/.0025,          |t| ≤ 1/512.

The smallest unconditional contribution of this part alone exceeds .0000029 on every word. All other parts, including their frame choices, stay unchanged. This draws a positive classical distribution for either sign. There is no signed sampling or selection of outcomes.

The diagonal change tD is unchanged under place permutations, hence commutes with every turn. Its marginal vanishes on every proper subset at every unprobed stop. In particular the [mixed four-letter comparison](mixed_area.md) also stays fixed because its measurements and both A turns use only the four interior places. A measurement followed by further interactions can distinguish what the separate marginals cannot.

## Predicting the measured histogram

Let P be the original 729-entry reference histogram in the selected protocol. The change per unit t is D in the ordinary basis and D/4 on pooling. In any of the other three bases each computational word gives a uniform table, so the signed change there vanishes.

Use the [word inverse](return_modes.md) on the **difference** of the scaled return rates, with zero normalization change. It yields the changes in the seven sorted-count probabilities of the ordinary letters. Within each class distribute that change equally over its words. Apply the factor 1 or 1/4 and add to the measured P. Only the change has the required permutation symmetry. Applying the inverse directly to the survey background would require another hypothesis.

For predicted change d per unit t the entropy slope in nats is −Σ d(w) log P(w). Equivalently, weight each recovered class by the average of −log P(w) within that class, keeping the factor for the basis protocol. The logarithm is taken **before** the class average.

| Next | Histogram | Slope | Entropy change at +1/512 |
|---|---|---:|---:|
| B | Ordinary | .0046000793 | .00000889740 |
| B | Four pooled | .0007913449 | .00000153999 |
| A | Ordinary | .0003977334 | .00000077282 |
| A | Four pooled | .0000607722 | .00000011845 |

The change at −1/512 is negative in all four cases. The tests compare reconstructed and directly computed probabilities for every word at both signs. For the sign of the slopes, a reference error below 10⁻⁹ per word costs less than .031 × 10⁻⁹/(.00000356−10⁻⁹) < .000009 with exact d. The table reports numerical calculations. Experimental sampling precision remains open.

**Resolution at 290.** For B the two arms first separate at visit six by 1201/134381568 per unit t in the scaled rate. For A the first change at visit seven is −1291/2364899328 per unit t. At ±1/512 the differences in the raw two-yes probabilities have magnitudes about 1.16×10⁻⁸ and 7.11×10⁻¹⁰ respectively. At fixed reference histogram, the ordinary-basis entropy differential has absolute gain below 7779 from the B schedule and 9688 from the A schedule. The [longer B schedule](return_modes.md) reduces this to below 504. Multiply these bounds by the largest error in a scaled **rate difference** to bound the error in the reconstructed linear entropy change. Dividing by the preparation separation gives the derivative error.

**Orientation control.** Omit the common colour permutation on the added tensor products. The return rates averaged over rays cannot detect this change. In a sufficiently small neighbourhood of the reference the altered A direction gives pooled entropy slope **−.000106624**. Its sign differs from the table. The preparation convention and basis protocol matter.

## 2b · What this excludes

A boundary and volume using only the unprobed proper marginals cannot balance this full six-letter entropy derivative. The fixed tetrahedral volume is the one defined by the four-letter ruler. The experiment establishes neither its identification with proper volume nor the six-letter entropy as that of a physical ball. The calibrated three-holder entropy and the full histogram are different readings.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_return_survey"
~~~
