# The fourth signal distinguishes a false central reading

**The first three senders can agree exactly even when one launch has no local source change at all.** A fourth sender separates a central contact change from a correlation of four colours. The correction works for any admixture invariant under permutations of the six holders, with the other component in the stated marker family.

[Trials](fourth_signal.json) · [Calculation](fourth_signal.py) · [Checks](test_fourth_signal.py) · [Linear inverse in Lean](SixRadii.lean) · [Three regional readings](six_radii.md)

## 2a · A matched pair

Use the [six Level 4 holders and their own clocks](six_radii.md), supplied preparations and guides, fixed exterior and common charge. Start at the uniform reference B = I/729. Compare two changes. The amplitudes of this **control** were chosen to match the first three responses.

1. **Central.** Add 1/128 times the inner preparation less the dephased preparation. The change of the central odd probability is 1/768. Positivity follows from 1/(128·6) < 1/729.
2. **Shared.** Draw six colours with probabilities

       Pr(word) = [1 + (945/1024) mean over four-site sets S of ∏_{j∈S} zⱼ]/729,
       z = +1, −1, 0 on the three colours.

   All probabilities are positive. Summing out any three holders removes every product since the sum of z is zero. Every triple therefore has exactly the uniform register. The preparation commutes with every swap, so this persists at all unprobed stops. It changes none of the local energy, pressure or regional entropy slopes of the previous experiment. A receiver accessing more than a triple can detect it.

Use the same twelve rays and independent blanks at the first possible arrival. No intervening test. The following probabilities include all sends and misses.

| Sender to 288 | Elapsed records | Central hit | Shared hit |
|---|---:|---:|---:|
| 290 | 2 | .500000000 | .500000000 |
| 481 | 3 | .416666667 | .416666667 |
| 483 | 4 | .375142415 | .375142415 |
| 480 | 5 | .354181925 | .354522705 |

The first three agree by construction. The held difference is 67/196608. Absolute error .0001 per hit resolves it. The first three alone assign the same apparent source to both. On a half mixture the fourth correctly gives half the central change.

## Why the correction works

Use the previous a,b,c,d for changes in C = 3(tag−blank)/2. First give each holder the same independent single-colour preparation σ. Every contact away from the advancing front acts on unchanged product factors. At first arrival the tagged difference has passed once into each fresh site. Tracing out the old site after the half exchange sends a traceless difference X to (X+i[X,σ])/2. In a basis diagonalizing σ each off-diagonal matrix element picks up (1+i(λ_b−λ_a))/2, and each diagonal one halves. The average of the ray test is the trace of this channel on traceless matrices divided by eight, by the twelve-ray second moment.

For n = 2,…,5 links, expand the powers. The odd powers of the eigenvalue differences cancel between opposite ordered pairs. Thus

    Cₙ = 2⁻ⁿ [1 − binom(n,2) u + binom(n,4) v],
    u = (3s−1)/4,     v = (9t−6s+1)/8,

where s is the mean of one swap and t of two disjoint swaps. Indeed s = tr σ², t = s², and the fourth power sum divided by eight is 2u² in three colours.

This affine identity extends to **all permutation-invariant preparations**, even correlated ones. Tensor powers of density matrices span the invariant Hermitian operators over the reals. A linear functional vanishing on them gives a homogeneous degree-six polynomial vanishing on all positive definite matrices by scaling. It vanishes everywhere, so polarization gives zero on all symmetrized tensors. No decomposition into a positive mixture of independent preparations is assumed.

### A calibrated inverse for this larger class

For any exchangeable change the odd changes on the three types of link all equal −2δu/3. Subtract the three-column marker prediction for those changes from the above formula. The residual across the four paths is exactly (0,0,x,5x/2) with x=(δv−2δu)/16. In the shared control δu=0 and δv=(945/1024)/270. Hence c=7/32768 on both trials.

By linearity the same residual form holds on the span of the exchangeable and marker differences. In that class

    x = (28/67)[d−(−93a+38b+36c)/336],
    o = 8a/3,   m = 32b/9−8a/3,
    i = (264a−1664b+3840c−1536d)/603.

Equivalently remove x from c before using the original inverse. The [tests](test_fourth_signal.py) enumerate all 28 classical inventories, propagate the matched trial with every simultaneous contact active and check a separate biased product launch. A bound ε per raw probability, including blanks on both arms, allows errors of at most 6ε per contrast change and (7304/603)·6ε on i. At .000005 per probability the two inferred central changes are separated even under this conservative allowance.

The calibration uses the four measurements for four unknowns. A further held test is available from the direct central colour repeat, predicted to **decrease by 1/3072** on the central arm and stay unchanged on the shared arm. The receiver does not identify an arbitrary correlated launch. This is a source comparison. Whether the relevant stress in a common spacetime includes additional nonlocal contributions is still open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.fourth_signal"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_fourth_signal"
~~~
