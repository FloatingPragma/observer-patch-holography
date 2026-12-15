# How accurate must the paired readings be?

**At 0.1% relative error per gain and per signed separation, both reconstructed contractions are strictly positive. At 0.01% their intervals separate.** This uses only the [ten paired readings](ten_rays.json) from group 4077605815, the directions and the step. Neither the gain eigenvalues nor the expected curvature enter the inversion.

[Calculation](ray_precision.py) · [Enclosures](ray_precision.json) · [Controls](test_ray_precision.py) · [Finite identities](AffinePatch.lean) · [Instrument](ten_rays.py)

## 2a · Errors in the reported gain and separation

Keep the specified two-copy preparations and step e=1/5. For each W, allow each of its two gains and the magnitude of its negative separation to be multiplied independently by any factor from 1−δ to 1+δ. This is a simultaneous deterministic error budget, including correlated perturbations. Expand the saved magnitude by ±5·10⁻¹² for decimal rounding. Then multiply its lower endpoint by (1−δ)²/(1+δ) and its upper by (1+δ)²/(1−δ).

The separation budget concerns the **signed quadratic** reading. For example, in the [sign comparisons](../row_26/neutral_collision.py) allow absolute error ε per single-copy odd probability and per two-copy sign score entering a collision word. The three differences p,q,z in the meter then have errors bounded by 2ε,4ε,3ε, respectively, with ideal magnitudes ≤1. Each collision word has error ≤3ε. The squared imaginary difference has error ≤6ε. Expanding −4(pq−z²−imaginary difference squared) gives error ≤72ε+68ε². The nominal magnitudes here are .02, .03 or .04. Thus ε=2.5·10⁻⁸ suffices at δ=.0001 for the separation part. Gains need their own budget. This is a sufficient precision target, with no sampling or hardware accuracy inferred.

## 2b · Invert before testing the sign

For each pair let u,v be the positive magnitudes of W₊,W₋. Bound Q=−2/[e²(u+v)] by moving both to the same endpoint. Bound T=(u−v)/[e(u+v)] by moving them to opposite endpoints. For the temporal direction 0, the six single-axis probes ±i and the three joint probes ij, the free symmetric form and covector are reconstructed by

    g₀₀ = Q₀                         L₀ = T₀
    g₀ᵢ = (Q₊ᵢ − Q₋ᵢ)/2              Lᵢ = 2(T₊ᵢ − T₀)
    gᵢᵢ = 2(Q₊ᵢ + Q₋ᵢ − 2Q₀)
    gᵢⱼ = 2(Qᵢⱼ − Q₊ᵢ − Q₊ⱼ + Q₀).

The six unused slopes remain checks. Outward ball arithmetic at 160 bits puts all four leading principal determinants below zero, so the symmetric elimination pivots have signs −+++. The determinant of the matrix formed by adjoining column L and row (Lᵀ,0), divided by det g, equals **−Lᵀg⁻¹L**. This avoids assuming a diagonal metric.

| δ | Field 0 | Field −1 |
| --- | --- | --- |
| .001 | [.0296808, .0600819] | [.0340759, .0674876] |
| .0001 | [.0425418, .0453210] | [.0482067, .0512640] |

At .0001 the nominal ratio −g₁₁/g₀₀ stays below 1.01. The [nonlinear gain control](ten_rays.py) keeps that ratio above 1.02. A synthetic spacelike log gradient with timelike probes returns a negative contraction, so the inversion does permit the opposite sign.

**Scope.** The signs belong to a finite response reconstruction. Calling the contraction a sectional curvature additionally requires the affine conformal gain, the specified two-point relation and the identification of that metric with observers’ physical clocks and ranges. Probe-direction or preparation errors that alter the design require a separate bound. No independent area observation follows from numerical conditioning.
