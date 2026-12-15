# Can the matter measurement itself shrink the surveyed boundary?

**At fixed field calibration the scalar contrast changes the energy reading but leaves the local interval, volume and area unchanged.** This fails the proposed entropy balance on that geometry. Conversely, requiring exact balance on a continuum of the centred caps predicts a specific response of the local ruler. The prediction is testable independently.

[Source and regional entropy](current_ball.md) · [Forecasts](ball_metric.json) · [Calculation](ball_metric.py) · [Checks](test_ball_metric.py) · [Gravity premises](../GRAVITY_PLAN.md)

## 2a · Separate the smooth signal from the interval

Compare the two unlabelled sign mixtures on the same cuts X=(m,r), around m★=1/2. Write T=m−m★ and P=T²+|r|²/3. In flat canonical field units the first arm uses each of T, the three rᵢ/√3 and (1−P)/2 with probability 1/5 and amplitude ±√(5t). The second uses (1+P)/2 with amplitude ±√t. Both means vanish. The right derivative at zero of the difference of their two-point functions is exactly

    K(X,Y) = −[(Δm)² + |Δr|²/3]/2.

Indeed the last two profiles contribute −(Pₓ+Pᵧ)/2. K vanishes at coincidence in every frame. In contrast, its mixed derivatives are diag(1,1/3,1/3,1/3), the canonical radiation stress change in these flat coordinates. The improvement term differentiates the identically zero coincidence contrast. K is real and symmetric, so [antisymmetric pulses](../row_27/angular_pulse.md) alone miss it.

Use signature −+++, S=|Δr|²−(Δm)² and L=1. Away from the null cone the canonical vacuum covariance is 1/(4π²S). For field gain A, normalize the covariance of the multiplied field by 4π² as in the [interval proposal](../row_28/affine_patch.md). Then

    W₀ = AₓAᵧ/S,       δW = 4π²AₓAᵧ K,
    δ(1/W) = −4π² S² K/(AₓAᵧ).

At fixed smooth positive A the change of the inverse is of sixth order in separation. At **every** point in the common wave domain the quadratic coefficient has zero first variation. The inferred metric g=A⁻²η_flat, its curvature and the areas of geodesic balls at fixed volume therefore stay fixed to first order. This applies to the centred gain A=m and to each recurring gain separately. Changing the incoming field between panels already changes the reference and gives no measurement of back reaction.

## A finite check for an independent detector

Use the [ten signed probe pairs](../row_28/ten_rays.json) of group 4077605815 on Level 202 radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The six named homes compare the [gain per continuing record and collision signs](../row_28/ten_rays.md). These simulations calibrate proposed reference values. The source profiles, identification of physical events and a field detector sampling their covariances remain supplied or open.

Take X₀=(1/2,0) and Y±=X₀±e(1,z), with u=|z|² equal to 0, 1/4 or 1/2. Let Dₑ be the source contrast derivative of W₊+W₋ divided by the vacuum sum. Its negative is the fractional slope of the paired interval estimate. As a control allow a fractional gain response λP between arms, keeping the gain and its first derivatives at X₀ fixed. With the [six-direction central difference](current_ball.py) of step 1/n,

    Dₑ = 2π² e⁴ (1−u)(1+u/3)
       + e² [ λ(1+u/3) + cₙ(1−u) ],     cₙ = 4π²/(3n²).

The cubic primitives shift the last two profiles by ∓1/(6n²). Thus the sampled K has an additional constant −1/(3n²), including at coincidence. The same correction applies to that finite contact readout. The ideal comparison uses c∞=0. A finite central difference applied to the launch and then treated as a physical field would require its own boundary entropy calculation.

At e=.2 the ideal fixed-gain forecasts for Dₑ are .031583, .025661 and .018423. **Halving the step divides the apparent fractional response by sixteen.** To test the quadratic control in the presence of contact error, form

    Yᵤ = (16 Dₑ/₂ − Dₑ)/(3e²),
    λ = 3 Y₁/₂ / 2 − 3 Y₀ / 4,      cₙ = Y₀−λ.

The calculation uses the saved ±.2 pairs and affine interpolation of the gain products for the smaller steps. It recovers λ=0 or the supplied .01 at n=128, 256 and in the ideal comparison for each gain. The remaining directions and a further halving check the forecast. In a direct test require independent field observations at all those steps. At e=.2, absolute error ≤10⁻⁵ per D including derivative, calibration and interpolation errors gives ≤.003188 error in λ by the sum of absolute coefficients. No such accuracy has been demonstrated. The inference isolates these two prescribed responses only.

## 2b · Which gain would exact balance require?

Use **only** the centred A=m comparison here. At fixed positive area coefficient η the [regional calculation](current_ball.md) predicts, for a static de Sitter cap of reference areal radius a,

    q(a) = √(1−a²),     R = a/(2q(a)),     s(a) = 8π²R⁴/15 = π²a⁴/(30q(a)⁴).

R is the corresponding flat diamond radius. Transfer of s to the entropy slope on the moving proper ball requires the same regional algebra and matching vacuum subtraction on both arms. Any uncompensated reference, regulator, edge or region contribution changes this test. At fixed calibration the predicted area slope is zero. A stationarity error smaller than s therefore excludes that identification of the area, given the entropy transfer. The finite field calculation alone does not establish the geometric premise G4.

To predict a change independently testable by clocks or ranges, allow a smooth conformal change of g at fixed cut correspondence. Write b(y) for the **spherical mean** of δ log A at areal coordinate y on the reference static slice through m★. There m=m★/q(y) and |r|=my. The induced metric is dy²/q²+y²dΩ², so proper radius is arcsin a, area 4πa² and proper volume 4π∫₀ᵃ y² dy/q. Define F(a)=∫₀ᵃ y² b(y) dy/q(y).

The local area and volume elements change fractionally by −2 δ log A and −3 δ log A. The static slice has zero extrinsic curvature. A first-order normal tilt or displacement of the slice adds zero induced strain there. Tangential motion contributes through the boundary. For any smooth boundary shift with outward proper displacement ξ, fixed proper volume requires ∫ ξ dArea = 12π F(a). Its area contribution is (2q/a)∫ ξ dArea since the reference sphere has constant mean curvature 2q/a. Thus

    δArea|V = −8πa² b(a) + 24π q(a) F(a)/a.

This uses the round sphere's first variation, without requiring the perturbed sphere to be extremal. Nonconformal metric changes require more strain data.

**Prediction.** If s+η δArea|V=0 exactly at every radius from zero up to the test radius, then

    a F′−3F = a s/(8πηq),       (F/a³)′ = π a/(240η q⁵),
    b(a) = b(0) q(a) + π [q(a)⁻⁴−q(a)]/(240η).

The central calibration determines b(0). The homogeneous term drops out of every such area comparison. Three finite cap tests cannot establish the all-radius hypothesis. For fixed central gain the required products ηb(a) at a=1/4,3/8,1/2 are .00221917, .00558974, .01193481. They are forecasts for an independent survey.

**A control that matches the central tensor and fails the finite caps.** The trial λP gives δ(G+3g) at X₀ equal to 4λ diag(1,1/3,1/3,1/3) in cut coordinates by direct differentiation of the connection. On the slice P=[(1/q−1)²+a²/(3q²)]/4. Its area response per λ begins at −4π a⁴/15. Taking ηλ=π/8 matches the small-ball coefficient. The finite cap requirements on ηλ are instead .376705, .360691, .344974 respectively. For any common product the maximum absolute residual divided by the corresponding s is at least the difference of the extreme required products divided by their sum, above 4.39%. The test checks a closed antiderivative with interval arithmetic. An exact finite-cap balance is stronger than a leading small-ball result with remainders.

## A conditional tensor consequence

If the fractional gain response is spatially homogeneous in the flat cut coordinates, b(a) gives its value at m=m★/q(a). Hence on the sampled m interval the all-radius prediction forces

    f(m) = δA(m) = α m⁵ + constant,      α = π/(15η).

For b(0)=0 the constant is −α m★⁵. For any homogeneous A(m), the covariant components of E=G+3g are E₀₀=3[(A′)²−1]/A² and Eᵢᵢ=2A″/A−E₀₀. Linearizing at A=m gives δE₀₀=30αm² and δEᵢᵢ=10αm². This equals **2π/η times the transported radiation stress**, with the vacuum contribution subtracted on each geometry. It is a conditional implication on that interval. Angular averages alone cannot impose homogeneity. No recorded gain supplies f or an independent η, and this source has pressure. The result gives no cold rest mass, radial force or light deflection.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.ball_metric"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_ball_metric"
~~~
