# Which ten volume coefficients test a common gravitational response?

**Ten moving frames suffice to recover the local change of the Einstein tensor from calibrated short diamonds in four dimensions.** No radiation equation of state, vanishing trace or conformal metric is needed for this inversion. The [finite cap comparison](diamond_response.md) uses a more restricted geometry at finite duration.

[Exact decoder](diamond_frames.py) · [Coefficients and error gains](diamond_frames.json) · [Checks](test_diamond_frames.py) · [Matter experiment](current_ball.md)

## 2b · What C and the moving observers would record

Use the same two untagged scalar arms, with δ the difference of their right derivatives at zero. C and nine moving observers identify the same central event and match orthonormal frames across the arms. Each observer uses its own calibrated clock to mark two events on its geodesic at ±τ/2 from that centre. Compare records in the causal interval to estimate its proper four-volume Vᵤ(τ). A count needs independently established uniform event density or a correction. These are proposed observations. The sign tapes supply no such measurements.

In signature −+++ the first line of [Gibbons and Solodukhin, Eq. 36](https://arxiv.org/pdf/hep-th/0703098#page=7) gives

    Vᵤ(τ) / (πτ⁴/24) = 1 + τ² H(u,u) + o(τ²),
    H = (Scal g + 6 Ric)/180,       G = 30H − 12 tr_g(H) g.

For unit de Sitter the coefficient is −1/6. Require the expansion also for the first variation. For the positive volume or mean calibrated count N, form

    cᵤ = 4 δ log[Nᵤ(τ)/(16 Nᵤ(τ/2))] / (3τ²).

A constant multiplicative efficiency within each frame and arm drops out. This estimates δH(u,u). With simultaneous absolute error ε on each log slope and remaining expansion error ≤B s⁴ at both durations s, its error is at most E=8ε/(3τ²)+17Bτ²/12. Clock, frame, density and preparation errors need inclusion or separate bounds. Even a common fractional clock drift χ in true durations per nominal unit adds −χ/3 to the limiting coefficient on unit de Sitter.

Use the [existing ten-frame inverse](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean) on **δH**. Its probes are C at rest, six (5/3,±4eᵢ/3), and three (3,2eᵢ+2eⱼ) for i<j. Apply the trace conversion above in the matched tetrad. The exact worst errors in δG₀₀, δG₀ᵢ, δGᵢᵢ and δGᵢⱼ (i≠j) under this error box are respectively

    (117/2, 27/4, 45, 297/8) × E.

They are absolute row sums of the combined decoder. Each row's signs attain its bound. Fewer than ten scalar coefficients cannot determine an unrestricted symmetric tensor. Omitting the 23 joint probe, for example, hides δRic₂₃. Hold out (3,−2e₁−2e₂). Predict its coefficient from the 12 joint value minus 27/10 times the sum of the two signed axial differences c₊ᵢ−c₋ᵢ. The residual allowance is 64E/5. No measurement of the Weyl tensor follows.

## Compare the source, then challenge the inference

At m★=1/2 the [centred scalar comparison](ball_metric.md) predicts orthonormal stress slope diag(1,1/3,1/3,1/3)/16. If δG=κ δT in the common frames, the rest, axial and joint volume coefficients divided by κ must be **1/480, 91/12960, 7/288**. The frame ratios test the shape. An independent κ is required for the strength. Using frame differences alone loses a common offset, including the effect of an added multiple of g.

For example, on homogeneous g=(m+t f)⁻²η_flat, direct differentiation gives 15cᵤ=(γ²+1)mf″−5f′ in the limit, with γ=u⁰. Two different boosts resolve both derivatives here. The radiation ratio requires mf″=4f′. A constant f is invisible.

**Why a finite list needs error bounds.** Even in this subclass fix f(m★)=0. Then the conserved spatial momentum magnitude p=√(γ²−1)/m★ stays fixed. With A=m+t f, each geodesic half integrates

    dτ/dm = 1/[A√(1+p²A²)],       dx/dm = pA/√(1+p²A²)

along its spatial direction. Set both integral variations to zero to keep both tips fixed to first order. The coordinate cone then stays fixed and δV=−4∫ f(m)m⁻⁵ d⁴x on it. For finitely many durations and frames these impose only finitely many integrable kernels on smooth compact f near m★. Together with point evaluation they cannot span either point derivative or any nonzero combination of the two, since all are order-zero functionals. Thus both derivatives can be prescribed independently with **all** those first variations zero. This leaves the limiting reconstruction intact and rules out its unrestricted use at fixed resolution.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.diamond_frames"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_diamond_frames"
~~~
