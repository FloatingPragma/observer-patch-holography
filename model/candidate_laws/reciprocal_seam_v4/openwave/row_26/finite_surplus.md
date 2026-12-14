# From three colour records to a test for curvature

**The measured quantity on this preparation is an entropy gain of 0.044944 nats.** The same change in the local modular charge also occurs on a preparation with an entropy *loss* of 0.210334 nats. The two end observers distinguish the two. This gives a positive input to the [finite sign theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L995-L1013). Applying it to spacetime still requires a calibrated physical region.

[Calculation](finite_surplus.py) · [Predicted frequencies](finite_surplus.json) · [Rational error bounds and controls](test_finite_surplus.py) · [Finite algebra in Lean](FiniteSurplus.lean)

## Two readings

On the [Level 1 released path](patch_charge.md#what-is-measured) use the same 26 supported channels, the same visit order and the same observers throughout. These are simulated follow-ups on recorded contacts. The exact release, manifest and archive digests are in the receipt. On fresh copies 16 reports its own colour repeat across the first visit, and 0 and 12 compare their launch colours in a common basis. Average over the same four bases. These are separate acquisitions. The outside histories at counts four and six give an [independent instrument](patch_exterior.md).

For the stationary mixtures uniform within branches with multiplicities (10,8,8), write r for the first frequency and c for the second. Inverting the two measurements gives the three probabilities

    p = 3−4r,   S = (4c+1−4p)/3,
    H = (1−S)/2 + √7 [p−(1−S)/2],   L = 1−S−H.

Read the entropy of the 26 outcomes as −Σ wᵢ ln(wᵢ/nᵢ) with w = (S,L,H) and n = (10,8,8). This reconstruction needs the prepared symmetry and support. Hidden variations inside a branch can invalidate it.

| Preparation | 16 repeats | 0 and 12 match | Change in modular charge | Change in entropy, nats |
|---|---:|---:|---:|---:|
| [Consistent reference](patch_charge.md#a-precise-consistency-test) | .69403099 | .35986227 | 0 | 0 |
| Uniform on all 26 channels | .67307692 | .34615385 | +.092210 | +.044944 |
| Same adjacent tables | .67307692 | .46009048 | +.092210 | −.210334 |

The uniform preparation gives the largest entropy gain possible at this fixed reference and support. For the last trial mix one tenth of it with nine tenths of the preparation (1−p/b,0,p/b), where p=4/13 and b=(1+1/√7)/2. The *full* two adjacent tables match individually before and after the first visit. Each sweep returns both mixtures, so this holds at all undisturbed stops. Multi-time histories and joint measurements remain distinguishable. The two trials also give the same change π Δp ≈ .263317 radians in the conserved relative action per sweep. The missing term in the entropy change is exactly the relative entropy to the reference,

    ΔS = 2s Δp − D(w ∥ w_ref),    s ≈ .550073.

It costs .047266 nats on the uniform trial and .302545 on its rival. Both have the same first derivative at the reference along the straight mixture paths with unit interval to the two endpoints. **Finite changes require the correction.**

If each displayed frequency is accurate to .0001 in absolute probability, the first change lies between +.04450 and +.04539 and the second between −.21166 and −.20901. This is a resolution requirement. No sample size or hardware precision is claimed. The test encloses √7 and the rates, including rounding, by rationals. The weights are affine in each variable separately. Every admissible weight vector is a convex combination of the box corners. Concavity bounds entropy below by its smallest corner value. Cross entropy against a fixed central distribution bounds it above by its largest corner value. A convergent log series bounds both with rational remainders.

## What is sufficient to force curvature?

Take the same region in both preparations. Suppose it is identified as a round ball, and its measured entropy is the regional bulk entropy. Include any missing channels and the apparatus in the errors. Write V₁ for its proper spatial volume after the intervention. Use R★ and A★ for the radius and area of a Euclidean ball of that volume. With one independently calibrated η > 0, use the following upper bounds in nats.

| Quantity | Allowance |
|---|---:|
| Reference slack C(V₀) − S₀ − η A₀ | e₀ |
| Target excess S₁ + η A₁ − C(V₁) | e₁ |
| Increase C(V₁) − C(V₀) | eᵥ |
| Reference excess η(A₀ − A★) | eₐ |

For a matched volume and a flat reference the last two vanish. The same proper-ball ceiling must apply in both preparations. Subtracting the bounds gives

    η(A★ − A₁) ≥ d = .04450 − e₀ − e₁ − eᵥ − eₐ.

This uses only the positive trial. With d > 0 no Euclidean round ball fits. Equating the ceiling to the entropy of the largest available register plus a constant area would already cost .044944 nats of reference slack, enough to destroy this inference. The [first-arrival comparison](prompt_balance.md) supplies a separate information ceiling and a test of its physical interpretation. The [outside prediction](patch_exterior.md) and [shared clock](../row_27/patch_clock.md) do not identify a proper ball. An area assigned from the entropy being tested cannot verify the bound.

A precise geometric consequence requires little more. Assume a regular spherical spatial survey with increasing areal radius r, proper radial increment dℓ and y = dr/dℓ > 0, f = y². Let R be the measured boundary radius, k = R/R★, x = r/R, I = V₁/(4πR³/3). Then

    I = 1/k³ = ∫₀¹ 3x² / y dx,
    min f ≤ k⁶ ≤ (1 − d/(η A★))³ < 1.

The first inequality compares a weighted mean with its maximum. On a smooth spherical slice the tangential sectional curvature is (1−f)/r², positive somewhere. The Gauss equation gives the spacetime tangential curvature by adding the determinant of the extrinsic curvature on that plane. Time symmetry makes the added term zero. Spherical symmetry of the embedding already suffices, since the two angular principal curvatures are equal and the added term is their square. Without such control a curved spatial slice alone cannot prove spacetime curvature. The result needs neither a small-ball expansion nor an assumption about a matter equation of state.

## When would the exterior respond?

Write m(r) = r(1−f)/2 for the geometric mass length and h = 2m(R)/R. A positive interior signal can disappear before the boundary. For instance f = 1−3x²(1−x)² on the ball joins a flat exterior with matching first derivative, y ≥ .9, and I−1 > .04. Its boundary mass vanishes. The sign of m′ changes.

Now require m(r) ≤ m(R) for all r, as follows from a nonnegative rest contraction on this time-symmetric spherical branch, and an independent floor y ≥ b > 0. Since m(0)=0 these premises give h ≥ 0. For y ≤ 1,

    b(1+b) x (1/y−1) ≤ x(1−y²) ≤ h.

The left term is nonpositive for y > 1. Integrate with weight 3x dx and use 2(I−1)/3 ≥ 1−k². This gives the following dimensionless bound

    η A★ h ≥ b(1+b) d.

[Lean](FiniteSurplus.lean) checks the subtraction, pointwise inequality, volume ratio and finite sum. For a continuous survey each shell contributes its weight times x(1/y−1) at a mean-value point. No claim that one measured radius per shell is such a point is needed. A sampled approximation requires its own quadrature error.

A stronger numerical bound follows by replacing 1−f by its largest allowed value min(h/x,1−b²) in the volume integral. This upper envelope increases with h. For a **geometric control only**, a 1% area deficit and b=.9 give h ≥ .0171 by the linear inequality, about .017316 by the volume ratio and about .019752 by the integral envelope. Neither input is measured on the release. The last two estimates use floating-point calculations. [Two nested regions](annular_mass.md) give a separate route that can cancel the interior.

## What the two rows still require

Assume a common static spherical exterior with zero vacuum offset, no hidden shell at R, the [two exterior directional balances](../row_27/exterior.md#what-two-directions-give) with zero exterior stress and a common geodesic calibration. The [static theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2471-L2507) gives f=1−h/x there and lapse proportional to √f. Thus a lower bound h ≥ h₀ > 0 would imply all three comparisons below.

* Inward acceleration in area radius at release is hR/(2r²) on the test body's proper clock.
* For the [two tagged pulses](../row_27/exterior.md#the-records) at R and 2R the outer over inner interval ratio is at least √[(1−h₀/2)/(1−h₀)].
* For the same direct, outward rays with launch sine 1/2 and no turn, the [bend](../row_27/exterior.md#why-a-local-bearing-alone-misses-part-of-the-effect) is at least 2(√(15/16)−√(3/4)) h₀ radians.

**OW-26 requires the source normalization too.** Establish the rest balance through the source, independently weigh M = ∫ρ (dr/dℓ) dV including supports, and fix η in the same units. Then hR/2 = M/(4η) in units c = ℏ = 1. Inferring M by fitting the exterior would lose that test. **OW-27 requires the calibrated time and angle on the same ray.** [Two signed averages](../row_27/weak_exterior.md) can relax the exact exterior premise for the clock ratio and a lower bend bound. They leave a [pointwise release ambiguity](../row_27/weak_exterior_release.md). Neither the Level 1 tests nor the separate Level 202 histories supply these physical identifications.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.finite_surplus"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_finite_surplus"
(cd Lean && lake env lean -DwarningAsError=true "../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/FiniteSurplus.lean")
~~~
