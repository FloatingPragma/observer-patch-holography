# How much can the unobserved exterior change a local wave reading?

Use the [same signed wave filter](../../light_area/PAIRED.md), including its normalization and slope correction. Two observers on loops 0 and 2 use the earlier 24 rim sums. The group at 1597150344 on loops 15 and 16 compares 20 each, from launch through comparison 19. The [simulated signals](filter.json) come from the staggered electric and magnetic steps. The first two readings are 6 and 133/90 on loop 15, 6 and 202/135 on loop 16. Inverting each signal gives exactly the initial moments predicted from its measured ports. The two-step magnetic turn and the electric launch on a loop may use different stations. The receipt names both.

**Widest pair, widths 64 and 128.** Intervals below round outwards. Each assumes the measured linear step with the exact supplied inputs. These are bounds over possible exteriors, without a sampling model.

| Faces | First face | Second face | Harmonic mean |
|---|---:|---:|---:|
| 0 and 2 | 1.84617258 to 1.84731519 | 1.91780846 to 1.91830423 | 1.88130884 to 1.88214057 |
| 15 and 16 | 1.70741872 to 1.72044785 | 1.52270562 to 1.53046840 | 1.60978081 to 1.61990705 |

The [three-transfer comparison](README.md) tests only the second pair. Even the two individual intervals are disjoint there. The difference can arise because the returning signal samples different neighbours. This signed statistic is a proposed area estimator.

## Bound a trip outside the measured patch

Let C be signed seam-by-face incidence, G = CᵀC and A the diagonal of corner counts nᵢ divided by six. Work in the A inner product. For a real function on faces, sum squared pair differences at the three corners of each owner. Each seam is counted twice. The sum at a triple is three times the sum of squares minus the square of the sum, so 0 ≤ 2G ≤ 18A, including repeated corners. Thus X = I − (2/9)A⁻¹G is a self-adjoint contraction. This is the argument of the Chebyshev polynomials T in the filter. The averaging operator is R = (X+3I)/4.

The two surveys determine 1,059 complete face columns J. Let P project onto them, X₀ the restriction PXP to J and B = (I−P)XP. Write mᵢₛ for the number of seams between i inside and s outside. The sum mᵢ over s is the row sum of the retained Gram matrix since full rows sum to zero. There are 490 incidences across this boundary, all at depth 12. For each s at most 6Aₛ seams lead inwards, so weighted Cauchy gives

    ‖B y‖²_A = (4/81) Σₛ (Σᵢ mᵢₛ yᵢ)² / Aₛ
             ≤ (8/27) Σᵢ mᵢ yᵢ².

This requires no labels for the unknown neighbours. The registered corner and orientation rules must hold throughout the extension.

For formal t write U(X) = (I−2tX+t²I)⁻¹ = Σ Uₖ(X)tᵏ. Then 2Σ Tₖ(X)tᵏ = I+(1−t²)U(X). For a weight-one source e let μⱼ be the diagonal Tⱼ moment and μ⁰ⱼ its restricted value. Expand the resolvent about the block diagonal part of X, once from each side. The term with one crossing vanishes between inside vectors. In the term with two crossings keep the full resolvent in the middle. With the inner product extended bilinearly to formal series this gives

    Σ (μⱼ − μ⁰ⱼ)tʲ = 2t² ⟨B U(X₀)e, (1−t²)U(X) B U(X₀)e⟩_A.

The middle factor has constant coefficient I and subsequent coefficients 2Tⱼ of norm at most two. Bound ‖B Uₖ(X₀)e‖ by βₖ using the measured row sums above and square roots rounded upwards to 20 decimal places. With cⱼ = Σₖ₌₀…ⱼ βₖ βⱼ₋ₖ this proves

    |μⱼ₊₂ − μ⁰ⱼ₊₂| ≤ min(2, 2 cⱼ + 4 Σₗ<ⱼ cₗ).

The [replay](filter.py) uses scaled integer recurrences through degree 43, rational filter coefficients and 3.141592 < π < 3.141593. For each higher degree it drops the restricted moment and uses |μⱼ| ≤ 1. The first possible exterior change is at degree 26 for faces 0 and 2, degree 22 for faces 15 and 16. Thus every reported signed sum is independent of exterior choices.

## Checks that can fail

Withhold the last measured layer. Restoring it changes a diagonal moment at degree 24 or 20 respectively, strictly inside the error budget. This compares two restrictions. [Separate tests](test_filter.py) use exactly completed finite ring matrices, reject a ring outside the spectral support and evaluate the compressed filter directly by repeated multiplication with R. For the latter test z = I−R and the polynomial starts with z³. Agreement with this numerical check is independent of the Chebyshev expansion. The rational bounds, rather than this floating point calculation, certify the intervals.
