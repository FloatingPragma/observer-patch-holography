# Distinguishing an extra attraction from a change of background curvature

**A common vacuum term cancels out of a comparison of free releases.** A source increment then gives four times the extra inward acceleration at q as at 2q. On the same annulus the clock ratio and bend must both increase. A change in the vacuum term can imitate the clock result alone. The independent angle separates them.

[Finite bounds](contrast_exterior.py) · [Control readings](contrast_exterior.json) · [Independent ray checks](test_contrast_exterior.py) · [Source comparison](../row_26/contrast_mass.md)

## What the observer data supply

Use A and B in the [Level 4 experiment](../row_26/contrast_mass.md). Their undisturbed local costs agree to the tested precision. Their histories separate them. Under the stated entropy, volume, calibration and rest-balance premises a change in enclosed mass somewhere is required. To predict an **exterior** change also require a bound on the compensating mass D. With R the radius of B, the conditional result is R ΔM > .000806 − R D. Even a regular positive-density interior can have ΔM = 0 as the linked example shows.

## Independent exterior predictions

For both trials choose the same areal radii q and 2q outside both sources. Use [Inner and Outer](exterior.md#the-records), static observers with calibrated proper clocks, outward tagged geodesic light and an independent survey of angular separation. Use a ring of cross-calibrated receivers at 2q. Outer denotes the station that receives the tagged pair in that trial. The arrival location can shift when the source changes. Use a probe released from rest at each radius. Compare the change in r inferred from circumferences against the released probe's own proper time τ. Take c = ℏ = 1.

Assume the [rest and radial equations](exterior.md#what-two-directions-give) in a smoothly matched static spherical vacuum exterior. Keep a common vacuum term Λ. With x = r/q, h = 2GM/q and λ = Λq²/3, write f = (dr/dℓ)². The rest equation integrates to f(x) = 1 − h/x − λx². The sum of rest and radial equations still has vanishing vacuum contribution, giving lapse proportional to √f. Restrict the comparison to 0 ≤ h ≤ 1/4, 0 ≤ λ < 1/7 and 1 ≤ x ≤ 2. Then f is positive. G and the mass must be calibrated independently of the pull.

The geodesic equation at rest gives q j = q(−d²r/dτ²) = f′(x)/2 = h/(2x²) − λx. For an independently established positive ΔM,

    Δj(q) = 4Δj(2q) = Δh/(2q) = G ΔM/q² > 0.

This is an increment. The outer absolute acceleration can still point outwards. At a common λ the source contrast supplies Δh > 2G(.000806 − R D)/(qR) under the additional assumptions above.

On separate trials Inner sends two identified signals at sine s = 1/2 to the radial direction. Outer measures the received interval divided by the sent interval, z, and arrival direction θ. The surveyed angular separation Φ and the bend B on this direct outward path obey

    Z = z² = f(2)/f(1),       sin θ = z/4,       B = Φ + θ − asin(s),
    Φ = ∫₁⁄₂¹ s / √H du,      H = 1 − s²u² − h(1−s²u³) − (1−s²)λ.

Substitute u = 1/x in the [ray equation](exterior.md#why-a-local-bearing-alone-misses-part-of-the-effect). H ≥ 11/28 rules out a turn. The common vacuum term gives

    ΔZ = (1−7λ) Δh / [2 f_A(1) f_B(1)] > 0,
    ΔB > ΔΦ > .13545 Δh radians.

Indeed ∂Φ/∂h integrates s(1−s²u³)/(2H^(3/2)). Since H ≤ 1−s²u² ≤ 1−s²u³, the derivative is at least [asin(s)−asin(s/2)]/2. Six positive terms of the integrated binomial series already give .13545. The arrival angle increases as well. A local bearing alone duplicates the clock constraint here.

## What if λ is uncertain?

The two readings Z and Φ separate h and λ on this domain. Let ε_Z and ε_Φ bound pairwise differences between the readings of any two compatible models. The allowed parameter differences satisfy

    |δh| ≤ [ε_Φ + .381 (8/17) ε_Z]/.13545,
    |δλ| ≤ (8/17)[ε_Z + 1.357 |δh|].

To see this, take δh ≥ 0 by ordering the models. If δλ ≥ 0 both changes raise Φ. If δλ < 0 both raise Z, and −∂Z/∂λ = (3−7h/2)/f(1)² ≥ 17/8. The angular cancellation costs at most .381 |δλ| since ∂Φ/∂λ ≤ (3/32)(28/11)^(3/2). Finally 0 < ∂Z/∂h < 1.357 gives the second bound. At pairwise tolerances of 10⁻⁶ each the widths are below .00000871 and .00000604. These are conditional resolving powers. For individual error bars include both sides and the survey and correspondence errors.

**Mathematical control.** At h = .010, λ = .001 the squared clock ratio is 991/989. Raising h to .011 and λ to 6923/5930000 preserves this ratio and the terminal angle exactly, while Φ increases by more than .000155 radians. The receipt encloses the integral by increasing left and right rectangles. The joint inverse is a check against the source prediction. Using it to supply the unknown mass or G would lose the independent strength test. No static annulus, proper-volume match, mass increment or gravitational clock and light effect for these preparations has yet been measured in v4.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.contrast_exterior"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_contrast_exterior"
~~~
