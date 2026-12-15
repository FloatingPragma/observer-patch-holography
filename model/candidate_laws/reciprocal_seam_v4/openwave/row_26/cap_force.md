# When do three cap measurements predict an inverse-square pull?

**In a static spherical perturbation, three enclosing regions can fix the exterior radial metric to first order.** The stress and entropy premises must hold on all three, and the geometric density change must have one sign between the first and last rims. A separate radial clock condition then predicts the initial acceleration of a released body. The prediction uses the same strength that converts area to entropy.

This is a conditional finite-radius implication. The [counterexample](cap_control.md) reverses a local acceleration while preserving all three regional measurements when the sign restriction is dropped. The [clock and bearing test](../row_27/cap_ray.md) checks a second requirement on the intervening lapse. No v4 run has established these exterior conditions or measured the required cap integrals together.

[Area identity](cap_curvature.md) · [Stress identity](cap_stress.md) · [Fixed-volume test](cap_stationarity.md) · [Finite algebra in Lean](CapForce.lean) · [Control receipt](cap_force.json) · [Calculation](cap_force.py) · [Tests](test_cap_force.py)

## 2b · What must be measured together

Take a smooth, static, spherically symmetric change about one observer's de Sitter reference. Use c=ℏ=1. The centre C and three surrounding teams compare the same source change, with calibrated areal radii 0<a₁<a₂<a₃<L. L is the reference horizon radius. Each team needs its entropy comparison, proper area and volume on the same ball, its rest clock and the same independent stress reading. Replicas, event identifications, boundary displacements and orientation must agree. Follow a two-sided perturbation t at zero, subtracting the reference with L held fixed. The radial survey and clock convention give

    ds² = −N² dt_C² + dr²/F + r² dΩ²,      q(r)=√(1−r²/L²),
    F₀=q²,       N₀=q,        m(r)=−r δF(r)/2.

Here t_C is C's static reference clock coordinate. The dial t is a preparation parameter. All δ symbols denote derivatives at zero. Define the two material integrals E=∫δTₙₙ dV₀ and K=∫q δTₙₙ dV₀, supported inside the innermost rim. K weights the material variation by the central static time generator on the reference volume. Subtract any background and volume-element contributions before identifying it with the measured energy change. Independent evidence for a material cost, support and calibration is required. Neither the observed pull nor a mode's phase supplies K in this construction.

Use [the fixed-volume variation](cap_curvature.md) on each reference ball, with αᵢ=δAᵢ|V and σᵢ=δSᵢ|V. Denote q(aᵢ) by qᵢ. The geometry implies the first line. The second line contains the physical premises to establish.

    Zᵢ = ∫(q−qᵢ)₊ δGₙₙ dV₀ = −aᵢ αᵢ/L²,
    σᵢ = (2π L²/aᵢ)(K−qᵢ E) + ε₂ᵢ,       σᵢ + η αᵢ = ε₄ᵢ.

The finite conformal weight in the second line is stronger than a leading small-ball law. η>0 must be determined independently. The normal n is the local static observer's unit direction on each preparation. No equation equating curvature to stress has been assumed.

## Two adjacent averages

Put x=1/q and Yᵢ=Zᵢ/(8πqᵢ). Spherical geometry gives δGₙₙ=2m′(r)/r². Since dV₀=4πr²dr/q and the centre is regular, integration by parts gives

    Yᵢ = ∫₁^{xᵢ} m(r(x)) dx.
    4η Yᵢ = xᵢ K − E                       at zero error.

Subtract adjacent comparisons. Their average coefficients M₁₂ and M₂₃ must both equal μ=K/(4η). A useful form also works when the inferred lapse differences are tiny.

    Mᵢⱼ = (Yⱼ−Yᵢ)/(xⱼ−xᵢ)
        = (qᵢ+qⱼ)(qⱼ aᵢ αᵢ−qᵢ aⱼ αⱼ) / [8π(aⱼ²−aᵢ²)].

Thus observers can use areas and lapse values directly. This formula avoids subtracting two numbers near one. It still requires the geometric calibration. For example in the [control at L=10²⁴](test_cap_force.py) all three floating point lapses round to one. The regular expression recovers both averages.

With |ε₂ᵢ|+|ε₄ᵢ|≤eᵢ in nats the difference of Mᵢⱼ from μ is bounded by

    (qᵢ+qⱼ)(qⱼ aᵢ eᵢ+qᵢ aⱼ eⱼ) / [8πη(aⱼ²−aᵢ²)].

Add independent errors on geometry, material support, K and the gain. Lean checks the intercept and cancellation identities. It also checks the ordering and weighted saturation argument for finite lists. The integral derivation uses the displayed smooth assumptions.

## What promotes the averages to a local prediction?

If δGₙₙ has either fixed sign throughout the annulus, m is monotone. For the nondecreasing case

    M₁₂ ≤ m(a₂) ≤ M₂₃.

For the nonincreasing case reverse both inequalities. With equality of the two averages a continuous monotone function must be constant on the entire annulus. Any strict departure would contribute a strict difference on a subinterval. This argument allows nonzero density a priori and requires no sign condition in the core. It establishes

    m(r)=μ,         δF(r)=−2μ/r.

An absolute error e on each average implies |m(a₂)−μ|≤e. At distance at least a fraction h>0 from the *outer end of the corresponding interval* in x (left edge of 12 or right edge of 23), the bound is (2−h)e/h. For instance on interval 12 a fraction h has values at most the local m while the rest is at most μ+e. A finite error bound for m alone does not bound m′. [The control and averaged release](cap_control.md) explain what still follows without monotonicity or derivative control.

**Independent clock condition.** Put j=δ ln(N/√F). The [static spherical identities](../row_27/exterior.md#what-two-directions-give) give j′=r δ(Gₙₙ+Gᵣᵣ)/(2q²) with orthonormal components. One sufficient comparison is that this sum has one sign and the endpoints have equal j, using independent stationary clocks and radial rulers. Another sufficient condition is |δGᵣᵣ|≤δGₙₙ on the annulus. The latter also supplies monotonicity and makes both components vanish there by the cap argument. These are geometric restrictions to prove or test. Assuming an energy condition on matter alone would need a separate link to the geometry. A common time normalization cancels. The two controls show the cost of losing either condition.

## A prediction a released observer can test

At each r release a test body momentarily at rest relative to a stationary team. Use its own proper time τ and the surveyed areal radii of nearby events to determine d²r/dτ². Assume a geodesic test body and a common geometry. The radial geodesic equation at release gives −F ∂ᵣ ln N = −F′/2 − F ∂ᵣ ln(N/√F). The vacuum value is +r/L². With the two conditions above, the **change per unit source dial** is

    δ(d²r/dτ²) = −μ/r² = −K/(4η r²).

This is an inward change for K>0. The sign of the total acceleration also depends on the vacuum term. This particular acceleration uses areal radius and the probe's clock. A supported accelerometer and the second derivative of a different distance need their own conversions. The [angular and timing experiment](../row_27/cap_ray.md) uses this same exterior. The echoes and angular drift of a routed tag require independent justification before being used as direct light rays.

The inference fixes an effective strength 1/(4η) in these units. Substituting a known gravitational constant into η would make the strength circular. Establishing a mass test would also require identifying K for matter in a rest frame and checking the passive probe's response. The finite implication supplies neither an unexplained galaxy profile nor a particular particle mass.

## Numerical controls

Take L=1, η=1, aᵢ=(1/4,3/8,1/2), K=.04. A uniform density within 1/8 and a quadratic density within 1/5 have different local energies and different entropy and area derivatives. Both controls impose the target gravitational relation for verification. The density has a sharp edge and m is continuous and piecewise continuously differentiable. Integrate by parts on both sides of that edge. The interface terms cancel. The exterior tested here is smooth. The calculation integrates stress, perturbed radial volume and initial releases separately. Both return M₁₂=M₂₃=.01. With 10⁻⁶ nats of combined error per cap the respective bounds are 5.742×10⁻⁷ and 5.142×10⁻⁷. In the exact controls the three acceleration changes are −.16, −.071111… and −.04. The [signed control](cap_control.md) and [interior clock change](../row_27/cap_ray.md) are essential failure tests.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.cap_force"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_cap_force"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/CapForce.lean)
~~~
