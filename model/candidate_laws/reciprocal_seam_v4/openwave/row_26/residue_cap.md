# Two count widths separate scalar stress from the rim

**One bit and two bits distinguish a negative bulk response even when both entropy readings are positive.** A third bit tests the separation. This works for the [tilted de Sitter comparison](tilted_cap.md) and the [central scalar contrast](current_ball.md). A different quadratic pulse fails the two-width prediction.

[Calculated slopes](residue_cap.json) · [Replay](residue_cap.py) · [Checks](test_residue_cap.py) · [Number flags and order of limits](../consensus/count_flag.md)

## 2a · Readings in the scalar limit

C uses the same scalar and three gradient channels of the interval clock. For each mode keep the remainder of its count modulo m=2,4,8. All three readings can come from the same three low bits. Write yₘ for the slope of joint Shannon entropy in nats, differencing the two untagged preparations. D independently integrates the improved normal stress with the conformal ball weight, including 2π. Call this K. Write B for the scalar boundary term (π/3)∮δ⟨ψ²⟩ on the flat rim. For the class below,

    yₘ = (1−m⁻³)K + (1−m⁻¹)B,
    K = 32(3y₂−2y₄)/21,     B = (16y₄−18y₂)/3,
    y₈ = 13y₄/8 − 11y₂/16.

The inversion fits no coefficient. One unknown common positive gain preserves the signs and the last equality. Relative gains between widths must be fixed. Error ε per slope contributes at most 160ε/21 to K.

## Why the powers differ

In the flat rest frame of the diamond of radius R put its centre at T=0, r=0. Let f be a quadratic wave and g affine,

    f = c + aT + b·r + qT² + T l·r + rᵀA r,     tr A=q,
    g = d + eT + h·r.

Take displacements by (f±g)/2 with a hidden fair overall sign, times the square root of the drive. Subtract the minus slope from the plus slope. Thus the squared-field contrast is fg. Linear combinations of such slope tests are allowed. Changing the flat frame by a boost and translation preserves this class.

For frequency x>0 put H=2π√x/sinh(πx). The [flat clock transforms](current_ball.md#a-finite-word-c-can-count) give scalar amplitude RH times c+iRax+qR²(1−2x²)/3. The gradient vector gives R²H√((1+x²)/3) times b+iRxl/2, using the derivative of the squared clock Jacobian for the last term. Multiply each channel by the conjugate amplitude for g and sum the real parts. The resulting number change density is H²(C₀+C₂x²), with

    C₀ = R²cd + R⁴(qd+b·h)/3,
    C₂ = R⁴(ae−2qd/3+b·h/3).

Direct angular averaging of fg gives B=4π²C₀/3. The improved stress at the centre is (ae+b·h)/2−Δ(fg)/6=C₂/(2R⁴). Its spatial variation is affine so K=4π²C₂/15. The conformal transport in the tilted calculation preserves both integrals.

Multiply the density by 2πx for the full count. The constant and quadratic terms integrate to B and K respectively by exponential expansion of 1/sinh². The discarded quotient replaces 1/sinh²(πx) by m²/sinh²(mπx), giving fractions 1/m and 1/m³. For finite bins the calculation projects amplitudes before multiplying. It sums the actual m possible residues, using β Var(residue)/[N(1+N)] as the entropy derivative at thermal mean N and β=log(1+1/N). This lies between zero and β. On the refining bins the upper and lower frequencies differ by at most a factor two. Thus β ≤ 4πx and the absolute projected products are dominated after weighting by a constant times x H²(1+x²), integrable at both ends. This controls signed terms too.

## 2b · A held sign test

Use the [same preparation and calibrated domain](harmonic_stress.md) with f=1+x²−y², g equal to the affine gain, and the two orientations of the [tilted cap](tilted_cap.md). Take half the x-minus-y difference at areal radius 1/8 and speed .6. In the flat coordinates of that calculation write M for centre time, O for centre offset, w for the flat speed and Γ for its Lorentz factor. The four coefficients cd, ae, qd, b·h after differencing are O²M, 2OwΓ², M(wΓ)², 2OwΓ². The replay uses the stored guide calibration and rejects tips outside its preparation.

| Slopes in units of 10⁻⁶ | y₂ | y₄ | y₈ | K | B |
|---|---:|---:|---:|---:|---:|
| Bin level 8 | 5.79315 | 11.48763 | 14.68448 | −8.52697 | 26.50850 |
| Limit | 5.79316 | 11.48768 | 14.68469 | −8.52708 | 26.50871 |

An error below 10⁻⁶ per differenced limiting slope preserves the bulk sign. The [common conformal action](shared_metric.md) with rim cancellation and fixed-volume stationarity would require **positive** ηδArea=−K for this difference. Using the full scalar slope K+B without the cancellation would reverse that prediction. These are effective-field calculations. No calibrated physical area, observer boost, instrument precision or absolute gravitational strength is inferred from the flags.

## A failing control

Displace by the single radial wave T²+|r|²/3 with hidden sign. The density is R⁶H²(1−2x²)²/9. The new x⁴ term keeps 1−m⁻⁵. Consequently y₈ misses the two-width forecast by **+.03557 R⁶**. Three widths now recover the coefficients of the three powers, with B=4π²R⁶/27 and K=−32π²R⁶/945 from the sum of the last two. This extension uses the radial form. A pure quadrupole x²−y² has zero value and first derivatives on the central line and a nonzero rim. No number of widths on those four channels detects it.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.residue_cap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_residue_cap"
~~~
