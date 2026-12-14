# One radial calibration predicts a clock ratio and a bend

On a static spherical annulus the **rest and one radial boost** comparisons suffice for the exterior calculation below. They constrain how the rate of a clock changes relative to the radial survey. That relation would otherwise be a separate assumption.

**Extension.** [Two source preparations](contrast_exterior.md) separate an added attraction from a change in vacuum curvature. Their clock and angular readings bound both parameters independently of a free release.

This is a conditional implication for [the v4 gravity programme](../GRAVITY.md#what-would-suffice-for-gravity). The [intervals](exterior.json) use illustrative allowances. No v4 contact has been identified with this exterior.

## The records

Use areal radii R and 2R surveyed by circumference and static radial distance ℓ. Observer Inner records a tagged pair of pulses emitted one measured interval apart, each at a positive angle θ₁ to the outward radial direction with sin θ₁ = 1/2. The station Outer that receives both records their identifiers, arrival interval and direction of travel θ₂ relative to its own outward radial. The stations independently survey their positive angular separation Φ about the centre. Compare

* z, the arrival interval divided by the emission interval on clocks with the same calibrated unit,
* B = Φ + θ₂ − θ₁, the bend relative to straight propagation in the flat survey.

Require a static, transparent, nondispersive annulus, the same direct outward ray on both trials and a common optical, ruler and clock geometry. Use proper clocks and null geodesics of that geometry. With c = 1 and x = r/R the assumed smooth reconstruction on 1 ≤ x ≤ 2 is

    ds² = −A(x)² dt² + R² dx²/f(x) + R² x² dΩ²,    A,f > 0.

The parameter t cancels in every comparison. Use |1−f(1)−h| ≤ ρ. Obtain it from f(1) = (dr/dℓ)² at the inner boundary, or from the [independent source integral](#predict-the-boundary-from-the-source) below. Hold the clock and angular results out of the calibration.

## What two directions give

Use the directional identity of [the regional Einstein theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1160-L1198) and [its finite estimates](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean). For static and boosted directions in the common orthonormal frame,

    n = (1,0,0,0),   w = (5/3,4/3,0,0),

suppose |R² G(d,d)| ≤ e throughout for d = n,w. A sufficient budget in each direction, with the paper's errors and matched fixed-volume records, is

    R² [ (e_b + η e_a + e_s)/(η C_ℓ) + |Λ| + (2π/η)|T(d,d)| ] ≤ e.

Here C_ℓ uses the paper's small-ball radius. The budget includes the exterior stress, even for a probe or support. A finite radial grid requires a certified interpolation allowance, for instance L times half the maximum spacing in x for L-Lipschitz contractions sampled including both boundaries. The directional estimate alone supplies no such regularity.

Write u = R²G(n,n), v = R²G(r̂,r̂). Static spherical symmetry kills the time-radial component. Subtract the two contractions to get |u+v| ≤ 9e/8, hence |v| ≤ V = 17e/8. The opposite boost should agree. A general geometry would need the missing directions. Direct [tensor contraction](test_exterior.py) gives

    [x(1−f)]′ = x² u,      2x f A′/A = 1−f+x²v,
    [log(A/√f)]′ = x(u+v)/(2f).

Consequently a ≤ x(1−f) ≤ b with a,b = h ∓ (ρ+7e/3). Require F = 1−b > 0 and a > 8V. Then A increases and f ≥ F. Integrating the last identity gives

    |log z − ½ log(f(2)/f(1))| ≤ D = 27e/(32F).

Indeed equal emission spacing in static coordinates gives z = A(2)/A(1). For D < 1 enclose the drift factor by [1−D,1/(1−D)]. Combine the endpoint f intervals to obtain an upper ratio Z. In exact vacuum with Λ = 0, f = 1−h/x and z² = (1−h/2)/(1−h). Conversely z fixes h = (z²−1)/(z²−1/2) there.

## Why a local bearing alone misses part of the effect

The conserved ray energy A² dt/dλ and angular momentum r² dφ/dλ give

    q = sin θ = s A(x)/(x A(1)),   s = 1/2,
    dφ/dx = q/(x √f √(1−q²)).

Require s Z < 1 to exclude a turn. The terminal sine is z/4 regardless of the spatial factor f. Adding dθ/dx to dφ/dx gives the full bend

    B = ∫₁² q/[x √(1−q²)] [ 1/√f − 1 + x A′/A ] dx.

Relative to q₀ = s/x the weight in front of the bracket increases by a factor between 1 and M = Z √[(1−s²)/(1−s² Z²)]. Multiplying the bracket by x, the spatial term lies in [a/2,b/(2F)] because 1/√f − 1 = (1−f)/(√f(1+√f)). The clock term lies in [(a−8V)/2,(b+8V)/(2F)]. Their sum is at least a−4V/F. Thus with I = ∫₁² q₀/[x² √(1−q₀²)] dx = (√(1−s²/4)−√(1−s²))/s,

    I (a−4V/F) ≤ B ≤ I M (b+4V)/F.

For h = .01 and ρ = e = .000001 the [rational calculation](exterior.py) gives z in [1.002519871,1.002524274] and B in [.002041971,.002074478] radians. Keep the same clocks but set f = 1. Both local bearings still match, while B ≤ .001038120. Keep the radial survey but make A constant and B ≤ .001032878. Removing both gives zero. These are alternative geometries outside the joint premises. The windows stay disjoint with an additional .0004 radian total uncertainty per bend. Launch angle and radius ratio are fixed here. Include their calibration errors before applying the windows to data.

## Released probe and the missing source

If a probe released locally at rest follows the same timelike geodesics, its initial inward acceleration relative to the static station is g = √f A′/(R A), measured by local ranging on that station's proper clock. Therefore

    a−8V ≤ 2 R x² g ≤ (b+8V)/√F.

The same example gives [.009979666,.010070831]. This is the local distance comparison. In the [area-radius experiment](../row_26/directions.md#what-reaches-the-released-body) the probe carries its own clock τ and records the initial inward acceleration j = −d²r/dτ² = √f g. The factor follows from dr/dℓ = √f and zero initial speed. Only j has the exact inverse-square form in the ideal vacuum.

## Predict the boundary from the source

The [static spherical theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2473-L2513) and [Lean first integrals](../../../reciprocal_seam/openwave/experiments/static_exterior/Exterior.lean) give the exact calibration. Here is a finite-error use of the same integral. Require a regular centre, increasing areal radius through the source, no missed surface term and the same energy and area calibration throughout. Use c = ℏ = 1 and include all supports in T. Let

    κ = 2π/η,    G_N = κ/(8π) = 1/(4η),
    M_src = ∫₀ᴿ T(n,n) (dr/dℓ) dV = 4π ∫₀ᴿ T(n,n) r² dr,
    H = κ M_src/(4πR) = 2 G_N M_src/R.

Here κ denotes the Einstein coupling only. The separately declared [field action unit](../../../reciprocal_seam/SPEC.md#declared-construction) uses the same letter. No conversion between these quantities is assumed.

Suppose an independent source and ruler survey gives |H−h| ≤ δ, including uncertainty of the gain. Require |R²[G(n,n)−κ T(n,n)]| ≤ e through the interior including any vacuum allowance. Integrate the rest equation from the centre, where x(1−f) vanishes. Then |1−f(1)−h| ≤ δ + e/3. The exterior slope is now a held test. With no regular central reference the homogeneous integration constant would remain free.

For a common example use h = .01, δ = 2e/3 and e = .000001. This gives precisely ρ = .000001 above. On the exterior let the two bounds e apply to n and p = (2,√3,0,0) from the [radial survey](../row_26/directions.md). Vanishing static flux gives G(w,w) = [11 G(n,n)+16 G(p,p)]/27. Thus **the same inputs** yield both the clock and bending intervals above and |v| ≤ 5e/3. They also give

    2R x² j = x(1−f) + x³ v,
    |2R x² j − h| ≤ δ + 2e x³.

Release copies at both endpoints on the same source. Subtract before bounding, so the shared interior integral cancels. Write j₁,j₂ for the two area-radius accelerations. The rest integral from 1 to 2 contributes at most 7e/3 and the endpoint terms contribute at most 9·5e/3. Hence

    |j₁/j₂ − 4| ≤ 4(52e/3)/(h−δ−16e) < .007

for the example, with a strictly positive denominator. This ratio tests the shape alone. The two absolute accelerations also test the strength if η and the weighted energy are independently fixed.

A calibration control illustrates why the weighting matters. On a constant-density interior with f = 1−h x² and exact rest balance, replacing M_src by the unweighted proper energy multiplies H by ∫₀¹ 3x²/√(1−h x²) dx ≥ 1+3h/10. That shifts the predicted boundary by at least .00003 here, thirty times the allowance.

Matching an independently weighed v4 source to this integral, deriving the area gain, and establishing the proper regional bounds, common geometry and free propagation remain open. A fit of the boundary to the observed pull would lose the independent strength prediction.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.exterior"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_exterior"
~~~
