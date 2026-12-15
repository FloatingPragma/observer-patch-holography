# Which releases can three caps predict if curvature changes sign?

**An average over a shell survives. A release at a particular radius can reverse its response while all three caps, radial returns and rim clock ratios stay unchanged to first order.** Two cap slopes and one independent clock comparison over a shell suffice for the first averaged test below. Three slopes give a different average that isolates the inverse-square prediction when one relative clock and ruler comparison vanishes.

[Geometric premise](cap_curvature.md) · [Three-cap test](cap_force.md) · [Exact moments and numerical controls](test_cap_control.py)

## 2b · What observers compare

Use a static, spherical reconstruction around C in units with light speed one. At each surveyed sphere, relays report its areal radius r, their clock ratio to C, and the initial change of the areal radius of a probe released from rest. Use the probe's proper time τ, matched to the local stationary clock at release. The second derivative g=d²r/dτ² refers to area labels, not the acceleration that a freely falling accelerometer reads. Assume geodesic release. All δ quantities compare two nearby preparations at fixed r, with any reference expansion subtracted.

    ds² = −N² dt² + dr²/F + r² dΩ²,
    N₀=q=√(1−r²/L²),   F₀=q²,   x=1/q,   m=−r δF/2,   n=δ ln N.

Here t is the static coordinate tied to a comparison clock. Take 0<a<b<c<L. For regular changes at the centre the [curvature comparison](cap_curvature.md) gives

    Y(r)=Z(r)/(8πq(r)) = ∫₁ˣ m dx,      x′=r/(L²q³).

Indeed δGₙₙ=2m′/r² and the weight times the proper measure gives Z=8π∫(1−q(r)/q(s))m′(s) ds from s=0 to r. Integration by parts gives Y. An enclosed source passing the three calibrated stress and entropy tests would give ΔY=μΔx on both adjacent intervals with the same μ=K/(4η). This is an average of m in x, allowing a signed δGₙₙ.

The radial geodesic equation at release gives g=−F(ln N)′. Hence

    δg = −2m/(L²q²) − q² n′ = (m/r)′ − q² λ′,
    λ = δ ln(N/√F) = n + m/(rq²).

These are first-order identities before imposing a field equation on the shell.

## Two caps and a clock moment

For any adjacent pair [a,b], multiply the first expression by r/q and integrate. This gives

    ∫ₐᵇ (r/q) δg dr = −2(Y_b−Y_a) − [rq n]ₐᵇ + ∫ₐᵇ (rq)′ n dr.       (1)

The last two terms together are one comparison of the interior clocks and the endpoint clocks. A common change of clock normalization cancels. For b≤L/√2 the interior weight (rq)′ is nonnegative. Sample the releases in proportion to r/q and divide the right side by L²(q_a−q_b). No sign of curvature or equality of temporal and radial potentials is needed. The lapse **response** still needs clock data. Endpoint clocks alone miss the interior integral.

At exact reference geometry the error on the unnormalized prediction is at most 2(e_a+e_b)+2bq_b ε if the Y errors are bounded by eᵢ and each n error by ε in that range. Include additional errors for the shell placement, clocks, kernel and integral approximations. The test uses continuous synthetic profiles. Finitely many relays need a quadrature bound or a calibrated profile class.

## Three caps and the inverse-square average

Let J₁=∫ₐᵇ r dx and J₂=∫ᵦᶜ r dx. Take a continuous nonnegative weight φ with φ(a)=φ(c)=0 and φ(b)=1. Its derivative is r x′/J₁ on the first interval and −r x′/J₂ on the second. The primitive of r dx is r x−L asin(r/L). Integration by parts gives

    ∫ₐᶜ φ δg dr = −(Y_b−Y_a)/J₁ + (Y_c−Y_b)/J₂ + ∫ₐᶜ (φ q²)′ λ dr.    (2)

A constant λ suffices to drop the last term. It is enough that this **one** clock and radial ruler moment vanish. Measuring it requires an independent comparison, such as a clock ratio plus radial proper length per unit areal radius on the same shell. Equality of λ at the three rims does not suffice. The test varies λ by a multiple of (r−a)(r−b)(r−c) while leaving each rim unchanged.

When that moment vanishes and both secants give μ, (2) becomes

    ∫ₐᶜ φ δg dr = μ(1/mean₂ r − 1/mean₁ r) = ∫ₐᶜ φ (−μ/r²) dr,

where each mean is taken in x. This predicts an inward response for μ>0. At L=η=1, K=.04, μ=.01 and (a,b,c)=(1/4,3/8,1/2), the integral is −.00885097914 with ∫φ dr=.12346043422. Errors eᵢ in Y contribute at most (e_a+e_b)/J₁+(e_b+e_c)/J₂. Add the uncertainty on the independent moment. These gains do not bound a pointwise release.

**Mass stability.** Each secant estimates the interval mean of m with error at most (e_left+e_right)/Δx. If m is monotone across both intervals, m(b) lies between the two true means. If each mean is within ε of μ, then on the first interval

    |m(x)−μ| ≤ ε [2(x_b−x_a)/(x−x_a)−1].

For increasing m, the second mean bounds m from above. Bound the first integral above by (x−x_a)m(x)+(x_b−x)(μ+ε) and below by (x_b−x_a)(μ−ε). For decreasing m apply the same argument to −m. Reflect the bound on the second interval. At zero error continuity gives constant m everywhere between the rims. At positive error this argument controls neither the outermost endpoints nor m′.

## An indistinguishable signed change

Start with any common regular core giving m=μ on the annulus and N²=F there in a common static normalization. Set x₀=(x_a+x_b)/2, h=(x_b−x_a)/2 and s=(x−x₀)/h. Add to m on |s|<1 only

    Δm = A(x²−1) P⁽⁴⁾(s)/2520,       P(s)=s(1−s²)⁷.

Keep N²=F. This is a twice continuously differentiable change with signed ΔGₙₙ. The integral of P⁽⁴⁾ against every polynomial of degree at most three vanishes by integration by parts. Consequently all three Y remain unchanged. At the three rims the changes of the clock ratios, radial lengths and direct radial null return times also agree. The last two comparisons follow from the changes of the one-way integrals

    Δδℓ = ∫ Δm dr/(r q³) = ∫ Δm x²/(x²−1) dx,
    Δδt = 2∫ Δm dr/(r q⁴) = 2∫ Δm x³/(x²−1) dx.

The central clock calibration is common because the change vanishes throughout the core. Fixed-area volume slopes also agree by the geometric identity. The control passes both weighted release tests. It changes a pointwise prediction even with exact lapse matching.

At the relay x=x₀ the change of m is zero but P⁽⁵⁾(0)=2520. Hence Δδg=A x₀³(x₀²−1)/(h L²). At the radii above with A=.02 the relay r=.320681585 sees its predicted response change from **−.097241569 to +.020244794**. An added relay there could distinguish the two hypotheses by release. The pulse can be confined between any two sampled rims. It need not solve a vacuum field equation in that interval. The three integrated comparisons alone do not establish such an equation.

These are conditional comparisons of geometric predictions. The [v4 sign measurements](cap_stationarity.md) do not yet supply these three cap readings, a perturbed lapse profile or a release on the same calibrated region.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_cap_control"
~~~
