# Ten geodesic ranges against a curved reference

**A centre and four neighbours can distinguish a change of constant spatial curvature from arbitrary small movements of the five points.** One additional radius removes a common additive range error, even when the bearings and radii drift independently on both shells. A change of the length unit is a separate ambiguity.

[Calculation](vacuum_tetra.py) · [Synthetic readings](vacuum_tetra.json) · [Checks](test_vacuum_tetra.py) · [Signed station ranges](pair_flat.md)

## 2b · What the observers would need to agree on

Supply five matched events in one convex three-dimensional Riemannian patch of constant sectional curvature K, one centre and four neighbours initially at radius r with tetrahedral bearings. Require ten symmetric **squared geodesic distances** D on each trial. Positions can change. The following controls use the [two radii](rim_shift.md) .02 and .04 in a common calibrated unit. The ranges here come from model spaces. No v4 colour or clock comparison is identified as geodesic by this test.

Write S(x) for sin(√K x)/√K, x or sinh(√(−K) x)/√(−K) according to the sign of K. Put C=S′. Write rᵢ=√D₀ᵢ, dᵢⱼ=√Dᵢⱼ. The cosine law gives the four bearing vectors' Gram matrix, with diagonal 1 and

    Gᵢⱼ = 1 − 2 [S(dᵢⱼ/2)² − S((rᵢ−rⱼ)/2)²] / (S(rᵢ) S(rⱼ)).

At the reference G has off-diagonal −1/3. The common edge d satisfies S(d/2)=√(2/3) S(r). For first changes of the ten readings form

    γ = 4 d C(r) S(r) / [r S(d)]
    L = Σᵢ<ⱼ δDᵢⱼ − γ Σᵢ δD₀ᵢ = A δK
    A = 6 ∂ₖ d² = (4γr²−6d²)/K,     A at zero = −16r⁴/9.

The first sum runs over the six outer edges. At K fixed, differentiating the cosine law gives Σᵢ<ⱼ δGᵢⱼ = −S(d)L/[2d S(r)²]. For any bearing motions this sum vanishes, since twice the sum plus four before differentiation is the squared norm of the sum of the bearings, zero at the reference. This also covers a moving centre. Only a change of K remains, so calculate its coefficient with the positions fixed in radial coordinates. The edge equation gives ∂ᵣ d²=4γr/3. Scaling gives the displayed A. At zero use d²=8r²/3−8Kr⁴/27+O(K²r⁶).

## Offsets and an exact finite check

A changing additive bias b shared by all **squared** readings adds B b to L, B=6−4γ. For a common bias on **lengths** instead, B=12d−8rγ. Choose one convention. One shell cannot separate either bias from curvature. Indeed the four radial ranges and five independent bearing variations already account for nine directions at fixed K. The bearing Gram has one smooth constraint det G=0 near this rank-three point. Its leading three-by-three block is positive definite, so every nearby Gram satisfying this constraint is realizable in three dimensions.

Use the two rows (A,B) at the two radii. They are independent for |K|≤1. To see the scale, set u=√|K| r and α=√(2/3). Then √|K| d/2=f(u), with f=asin(α sin u) or asinh(α sinh u). For 0<u≤.04 both f′/α and f/(αu) lie between .999 and 1.001, while |f″|/(αu/3) lies between .99 and 1.01 by differentiation. Thus γ=4ff′/(α²u) differs from 4 by less than .01. Using |uf′−f|=∫₀ᵘ x|f″(x)|dx gives

    1.74 < −A/r⁴ = 24 f |uf′−f|/u⁴ < 1.81.

The bounds extend to K=0 by continuity. Doubling r multiplies |A| by more than 15 and |B| by less than 2.2.

For finite changes subtract a trial bias in its chosen units and solve det G=0 on both shells for the new K and the shared bias. At the reference the determinant derivative is 32/27 times the sum of the six cosine derivatives by the adjugate formula. Hence the same nonsingular two-row system ensures local uniqueness. The numerical inverse only seeks this local branch.

On K=−1,0,+1 the receipt changes K by ±.001, moves all radii and bearings, and adds either ±10⁻¹⁰ to squared ranges or ±10⁻⁹ to lengths. The two-row linear estimate errs by less than .00000864 in these examples. The finite inverse recovers the supplied changes to within 10⁻²⁷ from the stored ranges. This tests algebra at high precision. With exact reference parameters, each measured squared-range change in error by at most ε contributes at most (6+4|γ|)ε per row. The linear inverse amplifies ε by at most 1.66 × 10⁷ across the examples. Finite detector errors and nonlinear remainder need separate control.

A common multiplicative length change λ instead gives exactly the same ranges as curvature K/λ² with all radii rescaled. No number of shells can remove this freedom without a scale standard.

## Fixed-volume consequence

In this same model, if a separate ball has area F=4π S(r)² and volume V=4π∫₀ʳ S(x)²dx, holding V fixed gives

    (∂ₖ F)ᵥ = [3 V C(r)/S(r) − F]/K,     at zero = −4πr⁴/5.

This follows by differentiating F and V under the same length scaling. The tests check the negative sign at all three references for r=.04 by solving for the changed radius. This is a spatial result with scalar curvature 6K. It does not determine the time slicing, stress or a spacetime field equation. A varying curvature across either ball lies outside the constant-curvature inversion.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.vacuum_tetra"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_vacuum_tetra"
~~~
