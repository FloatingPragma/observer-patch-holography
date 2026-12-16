# Can one common field give both a regional entropy and a stress reading?

**2a · Yes for one controlled contrast in the effective scalar field.** C reads a clock signal and its three spatial gradients. D compares the changes of their correlations on fresh preparations. The entropy of C's four-channel number records and D's independent stress integral have the same limiting slope, **8π²R⁴/15** on a flat ball of radius R. Reading the clock signal alone loses the entire slope in the limit. An independent constant-field control has positive entropy slope at **zero** stress. The distinction is a scalar contribution on the rim.

[Colour contacts](../row_28/guide_current.md) · [Field and action](../row_28/current_field.md) · [Calculation](current_ball.py) · [Receipt](current_ball.json) · [Checks](test_current_ball.py) · [Cap geometry](cap_curvature.md)

A [binary flag](../consensus/count_flag.md) now implements a count comparison in the paired limit. One bit per mode retains 7/8 of this particular slope. [Two bits](../consensus/local_source.md) separate the local bulk source from the scalar rim at small radius.

## Preparation and measurements

Use the independent directions, increasing-m ordering, common gain calibration and Gaussian limit of the field construction. Divide the reading Φ by its known gain A to get the canonical flat field ψ. The extra apparatus here supplies coherent displacements and access to both quadratures of local field modes **before counting**. Ordered moments from separate terminal signs alone do not establish that access. The test uses no sphere archive.

Set T=m−1/2 and P=T²+|r|²/3 in a neighbourhood of the diamonds used below. Give C the following two protocols starting at the same vacuum. Each sign is equally likely. C receives no sign or profile label. Every launch counts.

* On path A choose one of five waves T, r₁/√3, r₂/√3, r₃/√3, (1−P)/2 uniformly. Displace ψ by the chosen wave times ±√(5t).
* On path B displace ψ by ±√t (1+P)/2.

Write δ for the **difference** A minus B of right derivatives at t=0. This comparison uses two positive preparations. Exchanging them reverses the answer. It does not implement a negative mixture weight.

All waves solve the free equation. Equivalently, at direction ν use z=m−ν·r−1/2. The angular averages of z, −√3 νᵢ z and (1±z²)/2 give the waves above. With the 1/(2π) field normalization the directional clock commutator is iδ′(h−h′)/(2π). A Weyl pulse exp(−iψ(g)) shifts its mean by g′/(2π). Choose g as 2π times the respective primitive with the same angular weights as the field. Smoothly cut it off outside the delay range in (0,1). One may set the integral of each primitive to zero with a smooth bump beyond that range. For angular orders zero and one this gives compact Cauchy data, since outside a large radius the angular integrals reduce to the vanishing zeroth and first moments of g′. Equivalently extend the local waves by smooth compact Cauchy data on a larger ball.

The coherent preparation has a direct limit under **supplied** control of exponentials of the smeared guide sums. For any fixed ordered product of these exponentials, factor its expectation by independent direction j of weight wⱼ. Expand each factor through second order in √wⱼ. The linear term vanishes. In every higher term the two outside smeared currents acting on the blank have bounded vector norms and each remaining operator has norm O(N) by the [guide estimates](../row_28/current_field.md). The remainder after order two is bounded by C N wⱼ³ᐟ² exp(CN√wⱼ). Its sum vanishes when N² max wⱼ tends to zero. The product therefore tends to the exponential of the summed ordered quadratic term, exactly the Gaussian Weyl expectation including the commutator phase. This applies also with a pulse and its adjoint bracketing a field test. It establishes convergence at fixed smooth settings. It gives no uniform cutoff or derivative error estimate.

As an independent check of the sign, the measured two-path imaginary contact is −1/2 at lag one and vanishes at larger positive lags. Against a primitive this gives the centred difference with step 1/N. Six directions ±eᵢ integrate these angular polynomials exactly. The first four waves are exact, the last two have errors ∓1/(6N²). In particular the equal-point contrast is still −1/(3N²) at finite N. A frozen turn removes the entire response. This checks a commutator kernel. A causal drive schedule and a finite Gaussian implementation remain separate.

## Two independent routes to the derivative

**Local gradients.** Multiplying the displaced means and summing with the preparation weights gives the smooth change

    δ⟨ψ(X)ψ(Y)⟩ = −[(m−m′)²+|r−r′|²/3]/2.

The diagonal vanishes. Differentiating once at each end gives diag(1,1/3,1/3,1/3) at coincidence. This tensor has zero Lorentz trace. In the scalar action's stress the improvement (gₐᵦ□−∇ₐ∇ᵦ+Gₐᵦ)⟨φ²⟩/6 vanishes in the contrast. For g=η/A² and φ=Aψ the lower-index stress change is therefore A² times this diagonal. It is covariantly conserved by the field equation, or by traceless conformal transport. The two arms use the same metric and subtraction prescription. State-independent curvature terms cancel. D can estimate the mixed derivatives with differences of smeared field correlations, independently of any entropy calculation.

**Full regional algebra.** Work first in a flat rest frame. Write F=(R²−|r|²)/(2R) in centred coordinates. For a coherent wave w the vacuum relative entropy in the scalar diamond is

    K(w) = 2π∫ F Tᶜᵃⁿ₀₀(w) d³r + (π/R)∫ w² d³r
         = 2π∫ F Tⁱᵐᵖ₀₀(w) d³r + (π/3)∮ w² dA.

The first line is [Longo and Morsella, Corollaries 5.5–5.6](https://arxiv.org/pdf/2012.00565#page=19) for three spatial dimensions and smooth compact initial data. The second uses Tⁱᵐᵖ₀₀=Tᶜᵃⁿ₀₀−Δw²/6 and ∂ₙF=−1 at the rim. See also [Herzog and Nishioka on scalar surface terms](https://arxiv.org/abs/1610.02261).

Here is why this **relative** entropy predicts an untagged entropy slope. On increasing finite oscillator families inside the ball each coherent displacement preserves the Gaussian entropy. The regional entropy increase is the Holevo information χ of the preparation labels in the field. For each path, with K the mean coherent relative entropy at t=1, the finite restrictions satisfy

    χⱼ + Dⱼ(untagged ‖ vacuum) = t Kⱼ.

Use smooth compact Cauchy tests dense in the ball, orthonormalizing the same real test list in L² for the position and momentum pairs. The free time-slice property and strong continuity of Weyl operators give the full open-diamond algebra in the union's von Neumann closure. The vacuum restriction is faithful. In each finite symplectic family reduce its covariance to a product of thermal modes. For one balanced sign pair rotate each mode to a real displacement αₖ√t. With thermal ratios qₖ, the [Gaussian overlap bound](strip_limit.md#3--why-forgetting-the-sign-matters) gives

    Dⱼ(pair ‖ vacuum) ≤ log cosh[t Σₖ |αₖ|²(qₖ⁻¹−qₖ)] = Oⱼ(t²).

Convexity covers the mixture of templates. By [convergence under increasing restrictions, Appendix A](https://link.springer.com/article/10.1007/s00220-021-04249-x), Kⱼ increases to K and χⱼ to χ. Thus χⱼ≤χ≤tK, giving χ′(0+)=K by taking t down to zero first. This defines the vacuum-subtracted entropy by finite restrictions without subtracting infinite entropies. Conditioning on the retained template **and sign** would instead give zero conditional oscillator entropy change.

The rim cancels pointwise between the two slopes. In the flat rest frame the result is 2π∫F d³r=8π²R⁴/15. A boosted ball within the same wave domain multiplies the result by (4γ²−1)/3. **Control** — a balanced constant plateau ±√t has zero gradient stress inside, yet gives 4π²R²/3 from the rim. A universal identification by bulk stress alone would fail.

## A finite word C can count

On the central clock take m=M+R tanh(s/2), f=dm/ds. Use fψ and f²∂ᵢψ, taking opposite small translations at fixed m for the three derivatives. Smooth time tests admit the spatial point limits in the vacuum norm. The reference correlations have no cross terms by parity and rotation. The flat clock kernels are −1/(4π²(Δm−i0)²) and 2/(4π²(Δm−i0)⁴). Transforming to s gives independent thermal modes with occupation n(x)=1/(exp(2πx)−1) and spectral weights x/(4π²), x(1+x²)/(12π²), respectively. The [clock strip argument](strip_limit.md) realizes the quadratures by approximation inside the open interval.

For x>0 let H=2π√x/sinh(πx). At level j use the [same nested bins](strip_limit.py) on [2⁻ʲ,j] in all four channels. For bin I let b=∫ᵢ H² dx and use the normalized amplitude H 1ᵢ/√b. Brackets denote its H²-weighted mean. The reference occupation is N=⟨n⟩. Record min(number,L) with overflow L=1+ceil(3j/(2π inf I)). Keep every bin on the same trial.

For the scalar channel the positive-frequency displacement for a unit constant wave is RH, since the Fourier transform of f is 2πRx/sinh(πx) and one divides by 2π times the square root of the spectral weight. Multiplying by T and T² multiplies that transform by d+iRx and d²+2idRx+R²(1−2x²)/3 respectively, with d=M−1/2. A unit spatial gradient gives R²H√((1+x²)/3) from the transform of f². Projecting **before** squaring and differencing the paths eliminates d. The changes of mean number per R⁴ are

    scalar                 b [⟨x⟩²+(2⟨x²⟩−1)/3],
    three gradients        b ⟨√(1+x²)⟩²/3,
    sum                    b [2⟨x²⟩−Var(x)−Var(√(1+x²))/3].

The reference number word has independent geometric components. The number probabilities of a displaced thermal mode change to first order as a geometric mean shift, as in the [counting calculation](field_entropy.md). Thus the joint Shannon entropy derivative uses only the marginal shifts, even though a shared preparation can correlate several channels. Multiply each sum by the N derivative of

    (1−exp(−βL)) [(1+N) log(1+N)−N log N],     β=log(1+1/N).

The limiting answer per R⁴ is ∫₀^∞16π³x⁴/sinh²(πx) dx=8π²/15 by exponential expansion. The scalar channel alone integrates to zero. The finite predictions in nats per R⁴ are

| j | modes | joint | scalar alone | one bit per mode | analytic fraction retained |
|---|---:|---:|---:|---:|---:|
| 4 | 448 | 5.255099 | 0.515200 | 4.773501 | ≥0.9349 |
| 6 | 2,816 | 5.263435 | 0.130639 | 4.777178 | ≥0.9844 |
| 8 | 15,360 | 5.263770 | 0.032713 | 4.777454 | ≥0.9961 |

For the bound take ε=2⁻ʲ. The relative bin width is at most ε. Each variance is bounded by the squared width divided by four, giving relative loss at most ε²/6 in the sum. β lies above 2πx/(1+ε) throughout the bin. Jensen bounds β above by ⟨2πx⟩, so positive covariance of x and x² also bounds the joint result by the ideal integral. Differentiating the clipped entropy costs a relative fraction at most exp(−3j)[1+max(L)(1+2πj)], using log(1+N)≤N and β(1+N)≥1. Below ε omit at most 16π ε³/3. Above j use 1/sinh²(πx)≤4 exp(−2πx)/(1−exp(−2πj))². These analytic losses vanish and give the last column without using numerical quadrature. The bound concerns ideal expectations. Finite trial noise, control precision, clock-mode approximation and deviations of finite guides from the field limit need separate bounds.

## 2b · The same test on three candidate caps

Take A=m and de Sitter length one. Match C's event at m=1/2 to the static rest slice m²−|r|²=1/4. For areal radius a, put q(x)=√(1−x²), M=1/(2q(a)), R=aM. The static cap and the flat ball have the same diamond, with centre-line tips M±R. The normal at areal radius x has flat boost 1/q(x), so δTₙₙ=(3+x²)/(48q(x)⁶). Transport of the traceless conserved flux gives exactly

    2π∫₀ᵃ [(q(x)−q(a))/a] δTₙₙ 4πx² dx/q(x) = 8π²R⁴/15.

The [checks](test_current_ball.py) evaluate the two flat coherent contributions separately and compare their difference with the static integral at a=1/4, 3/8 and 1/2. This supplies the matter-side contraction and conservation on the stated contrast **conditional on** the field, its algebra and the clock and interval assignments. The [Einstein premises](../GRAVITY_PLAN.md) still require physical calibration and a fixed-proper-volume area response on the same material. Neither counting the word nor equating a field metric to a clock setting establishes that response.
