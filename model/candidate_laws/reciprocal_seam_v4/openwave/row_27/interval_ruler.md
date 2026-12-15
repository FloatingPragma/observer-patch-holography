# Can one interval calibration follow two observers through an exchange?

**A separate fit at each stop can be misleading.** Fifteen pair comparisons admit flat 3+1 descriptions at each stop, with incompatible zero points. A much larger positive curvature gives both descriptions a common zero point. With four events held fixed, the two fitted descriptions then disagree on which way the observers' clocks run.

[Calculation](interval_ruler.py) · [Rounded match probabilities](interval_ruler.json) · [Checks](test_interval_ruler.py) · [Preparation](../row_26/survey_kernel.md)

## 2a · The comparison

Label 288, 291, 290, 481, 483 and 480 by 0 through 5 on the Level 4 guide of `20261203-electric-seams-v1`, seed 2026120113. The receipt gives the manifest SHA-256. These are calculated follow-ups using the supplied four-component survey reference and its fixed exterior. Release before B on 01,23,45. Each holder counts its own continuing records, including waits. Compare the following two lists of events on fresh copies.

* Old uses the output of B, before A on 12,34.
* New takes the output of 12 while retaining the four old events on 0,3,4,5. The two turns of A act on disjoint supports. Terminal readings on untouched holders can be taken before 12 and paired with the outputs of 12 without a simultaneous global stop.

Choose a common colour basis uniformly among the four mutually unbiased bases and compare the two letters of the desired pair. Their averaged match effect is (I + swap)/4. Write p = 1 − 2 Pr(match), the odd probability. Common rotations leave this comparison invariant. For example, p₁₃ rises from .22614975 to .27795169, while p₂₃ falls from .13099692 to .07919498. The full table requires separate copies. Its interpretation as one list of intervals is a hypothesis.

The old pair means also occur before B and after the full A. Each prepared mode v is a simple eigenvector of the sweep F = AB on its stock, by simplicity for Re F + 2 Im F. Both Bv and the complex conjugate of v are eigenvectors of Fᵀ = BA at the original eigenvalue, since the turns are symmetric unitaries. They agree up to phase. Real swaps therefore have unchanged expectations. The calculation encloses the mode columns and calibration with interval arithmetic. The test also propagates the three modes directly on all 729 colour words plus the uniform component.

## 2b · A common flat ruler fails

Try signed squared intervals proportional to Dᵢⱼ = pᵢⱼ + z off diagonal, with zero diagonal and one common positive scale absorbed into units. No shared elapsed time is assumed. For J the projection away from the constant vector, the centred Gram matrix −JDJ/2 on five contrasts shifts by zI/2. In signature (+++−) it can have at most three positive and one negative eigenvalue. Thus the **second smallest** must be zero. Conversely that condition gives a flat realization of the six intervals by factoring the Gram matrix.

For a sign check use contrasts to holder 5. The Gram entries are (Dᵢ₅ + Dⱼ₅ − Dᵢⱼ)/2. At zero and the lower ends below, the first five leading minors have signs +++−+, giving two negatives by successive pivots. At the upper ends the signs are +++−−, giving one negative. The uniform eigenvalue shift on orthonormal contrasts makes these brackets unique.

| Stop | Required z |
|---|---:|
| Old | [.0045827, .0045829] |
| New | [.0026194, .0026196] |

Absolute error ε per match probability perturbs the centred Gram by at most 5ε in operator norm by the row sums before projection. Each offset can move at most 10ε. Thus **ε ≤ .000098** still rules out a common offset. A varying overall positive scale alone cannot fix the difference.

## Weak constant curvature of either sign

The exclusion continues for |K| ≤ .0008, |Dᵢⱼ| ≤ .66 and ε ≤ .000009. Here K includes the choice of interval unit. In a common space form chart the ambient Gram is C/K with Cᵢⱼ = cos(√(KDᵢⱼ)), continued by cosh for negative arguments of the square root. This follows by solving the geodesic equation on X·X = 1/K with constant squared speed D, namely X″ = −KD X.

For nonzero K write C = 11ᵀ + KH. The cosine series bounds each off-diagonal of H + D/2 by |K| .66² cosh(√(.66 |K|))/24 < .019 |K|. Thus ‖H‖ < 1.651. For τ the normalized constant vector, τᵀCτ > 5.99. Removing this pivot from C/K leaves at most three positive and one negative direction for either ambient signature, (++++)− or (+++)−−. On contrasts the remainder is

    JHJ − K (JHτ)(JHτ)ᵀ / (τᵀCτ).

It differs from the flat Gram by less than (.095 + 1.651²/5.99)|K| < .551 |K|. Hence the combined offset allowance 20ε + 4(.551)|K| is smaller than the gap .0019631.

## A positive-curvature control and its causal check

Allow larger curvature. A fit exists with K near 13.72075277 and z near −.013861693, all six points on each cut separately in de Sitter space. Every pair angle lies between zero and π. The code certifies a unique root **within** half-widths .00001 and .0000001 about (13.720752770873846, −.013861693135592297). It makes no global uniqueness claim.

For each cut partition C into the leading five-by-five M, column g and final 1. The five leading signs +++−− certify four positive and one negative direction. Require the last Schur complement f = 1 − gᵀM⁻¹g to vanish. Its derivative is vᵀ(dC)v for v = (−M⁻¹g, 1). For two matrices the exact difference is v₁ᵀ(C₂ − C₁)v₂. With L the inverse midpoint Jacobian at the centre for the pair of residuals, the map x ↦ x − Lf(x) sends the box strictly inside itself and has derivative of maximum row sum below .5. This both locates the root and gives a sensitivity check.

Now reuse exactly the four anchor events. Work on the unit hyperboloid, so C supplies the inner products. The common anchor block A has negative determinant and signature (+++−). Its complement is a single positive direction. For an event with anchor products h, its perpendicular coordinate has magnitude √(1 − hᵀA⁻¹h). The 12 inner product fixes opposite perpendicular signs on the old cut and equal signs on the new cut. Up to one common reflection there are only two ways to join them. Adding the signed perpendicular products to hᵀA⁻¹h′ gives the old-by-new products for 1,2.

| Joining | 11 | 12 | 21 | 22 |
|---|---:|---:|---:|---:|
| First | 1.27 | .45 | .08 | 1.12 |
| Second | −8.41 | −5.89 | 13.78 | 10.09 |

A future causal curve in this embedding has future causal ambient displacement by convexity. Its endpoint product must be at least one. The second joining fails for holder 1. In the first both elapsed arrows are timelike, but their inner product Cᵒˡᵈ₁₂ + Cⁿᵉʷ₁₂ − .45 − .08 is about **+.52**, forcing opposite time orientations. Either joining also fails a causal link from old 1 to new 2. The interval tests retain these exclusions under ε ≤ 10⁻⁹ and exact reuse of anchor events. The rounded receipt is for display. The bounds concern probabilities and do not assert a sample size or achieved laboratory precision.

Only this proposed conversion of pair readings into geodesic intervals has been tested. Equal colours alone would not identify the anchor events. Other curvature branches, a nonlinear or direction-dependent ruler and independent clock or light readings remain possible. The test supplies no gravitational coupling or physical area.
