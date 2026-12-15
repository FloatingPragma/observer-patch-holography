# Which receiver should see the ray?

**The conditional exterior predicts both the receiving station and its clock ratio, with no light measurement used to set the strength.** A local bearing alone can be blind. Changing the lapse between the three shells can preserve the clocks and radial timing slopes yet change the receiving station. The intervening exterior law is essential.

[Three-cap force test](../row_26/cap_force.md) · [Curvature identity](../row_26/cap_curvature.md) · [Conditional forecast](cap_ray.json) · [Calculation](cap_ray.py) · [Independent ray integration](test_cap_ray.py)

## 2a · Records to withhold

Around C use three independently surveyed, static area shells of radii a < m < b. Let A be the tangential emitter on a. On b label a ring of receivers B(φ) by central azimuth in the emission plane, with zero on A's outward radius. Match their bearings and clock units in advance. The middle shell is transparent. For each setting of the same source dial t, A emits two uniquely identified pulses in the same tangential direction, separated by a measured interval on A's clock. On the first direct outward branch compare

* the azimuth Φ of the receiving station,
* Q = log(Δτ_B/Δτ_A) from the two local intervals,
* the acute angle β of propagation with the receiver's outward radial direction, reversing the reported sky direction if necessary.

Keep missed and ambiguous receptions as such. The test requires a resolved direct path and a static source throughout the comparison. A finite-distance deflection convention is D = Φ + β − π/2. This compares propagation angles in the surveyed radial frames. Subtract its vacuum reading at the **same** area radii. A sky angle alone cannot identify Φ. The ring, direct rays, stationary clocks and their common reconstruction are hypotheses here. These are forecasts, with no observed cap flight or assigned archive stations.

## 2b · Derive all three from the same exterior

Use c=1 and the [same source calibration](../row_26/cap_force.md), μ=K/(4η). On the whole traversed interval suppose the first variations are those of

    ds² = −N² dT² + dr²/F + r² dΩ²,
    F = 1−r²/L²−2tμ/r,       N = constant(t) √F.

This assumes the lapse relation as well as the radial response. Require 0<a<b<L, F>0 and a>3tμ. Assume measured light follows null geodesics of this geometry. The Killing parameter T cancels from the clock comparison. Set x=a/r, y=a/b, λ=(a/L)² and z=tμ/a. A tangential launch fixes angular momentum over conserved frequency to a/N(a). Repeated pulses then give

    Q = log[N(b)/N(a)],      sin β = y exp Q,
    Φ = ∫ᵧ¹ N(x) dx / [√F(x) √(N(a)²−x²N(x)²)].

Here N(x), F(x) inside the integral denote evaluation at r=a/x. Substituting the common lapse law reduces the denominator of the resulting integrand to √[1−x²−2z(1−x³)]. The de Sitter term cancels. At zero dial Φ₀=acos y. Differentiate in z, writing U=1−λ and V=1−λ/y². The integrable turning singularity stays at one because A holds its radius and launch direction fixed.

    Φ′ = ∫ᵧ¹ (1−x³)/(1−x²)^(3/2) dx = (2+y)√[(1−y)/(1+y)],
    Q′ = 1/U−y/V,        β′ = √[(y²−λ)/(1−y²)] Q′,
    D′ = Φ′ + β′.

The displayed antiderivative result follows by differentiating the right side in y and taking its value at one. Multiply by μ/a for slopes per unit t. A common change of time normalization disappears. Observed frequency at B relative to emission is exp(−Q). The same clock ratio predicts β for any static spherical lapse, leaving Φ as a distinct test.

**Blind comparisons.** At L²=a²+ab+b² both Q′ and β′ vanish, while Φ′ stays positive. For fixed y the bend slope vanishes once nearer the horizon. Put w=√(y²−λ). Its sign is the sign of

    (2+y) w(w²+1−y²) + (1+y+y²)w² − y³(1+y).

This increases strictly in w. It is negative at zero and positive at the clock null. At y=1/2 the two blind λ values are 1/7 and about .24167867. In the flat-reference limit the one-sided D′ is 2√(1−y²), approaching 2 at a distant receiver. Reading the full two-sided bending from this one outward leg would double the forecast.

## A control that preserves even the radial timing slopes

Keep F. Multiply N by 1+z f(x), where x₀=a/m, u=(x−x₀)/(1−x₀) and

    f(x) = (x²−λ) [4u(1−u)]³ (2u−1)   for x₀<x<1, zero elsewhere.

This alternative tests dropping the intervening lapse equation. It preserves the lapses and their first radial derivatives on all three shells. Their static accelerations and β therefore also agree. The extra radial travel time derivative per z in the inner annulus is −a times the integral of f/(x²−λ), in the normalization N₀=√F₀. It vanishes by reflection about the midpoint. The outer annulus is unchanged. Every direct radial return between the three shells has the same first variation, including conversion to station time.

The extra azimuth derivative is U∫ f(x)/(1−x²)^(3/2) dx. Pairing u with 1−u gives a **strictly positive** result since W(x)=(x²−λ)/(1−x²)^(3/2) increases. It exceeds U(1−x₀)² W′(x₀) 8/315 because W′ increases and the integral of [4u(1−u)]³(2u−1)² from 1/2 to 1 is 8/315. The alteration need not obey the intervening vacuum equation. Matching the three stations alone cannot establish that equation.

## Scale and resolution check

Take L=1, (a,m,b)=(1/4,3/8,1/2), K=.04 and η=1 as an illustrative input. These numerical slopes use the prescribed energy and area unit. No light, stress or volume data determine them here.

| Change per unit dial | Φ | Q | β | D |
|---|---:|---:|---:|---:|
| Common exterior | .05773503 | .016 | .008 | .06573503 |
| Extra from lapse control | .00835882 | 0 | 0 | .00835882 |

Angles are in radians. The check independently propagates the affine ray, uses the radial and transverse components in the receiver's orthonormal frame and differentiates the readings numerically. For the exact nominal metric family, symmetric stops ±h with h=.01 and absolute error 10⁻⁸ per raw angle or Q give slope errors below 1.06×10⁻⁶ for Φ, 1.02×10⁻⁶ for Q, 1.03×10⁻⁶ for β and 2.09×10⁻⁶ for D.

To reproduce the bound put d=h|μ/a|, X=1/(U−2d), Y=y/(V−2dy). Upper bounds on the first three absolute derivatives of Q in z are X+Y, 2(X²+Y²), 8(X³+Y³). For β differentiate β′=tan β Q′ twice, using tan²β ≤ (y²−λ+2dy³)/(1−y²−2d(1−y³)). For Φ the third derivative is bounded by 15 acos(y)(3/2)³/(1−3d)^(7/2) since (1−x³)/(1−x²)≤3/2. Multiply each third derivative bound by |μ/a|³h²/6 and add the raw error divided by h, adding the two angle bounds for D.

These estimates assume exact geometry, calibration and tangency. For a small outward tilt ε from tangent the nominal squared denominator in Φ increases by F(a) tan² ε. Bounding the old squared denominator below by (1+y)(1−3d)(1−x) gives a loss at most 2√F(a)|tan ε|/[(1+y)(1−3d)]. The sine of β acquires a factor cos ε. Include these errors along with finite receiver width, radial alignment and clock uncertainties. For a merely first-order exterior, finite-dial remainders need their own control. The example does not supply the missing physical stress, area and propagation premises of [the gravity test](../GRAVITY.md).

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.cap_ray"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_cap_ray"
~~~
