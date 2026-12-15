# The two-sided entropy test also fixes the integrated beam stress

**2a · Observer comparison.** C and D can compare smeared field correlations and regional entropy on the [same preparation](thermal_curve.md#one-preparation-for-all-three-observers). In each of the [three beam frames](null_beam.md#the-regional-prediction-and-its-check) the weighted improved stress has the entropy slope, with zero rim slope. This needs proof because convergence on bounded detectors alone gives no bound on gradients.

Use the supplied flat free scalar ψ=Φ/A and its vacuum. On the common diamond D given by |m−1/2|+|r|<1/5, the covariance change divided by t is

    Σᵢ sᵢ uᵢ(t) ⊗ uᵢ(t),     s=(1,1,−1),     v=(l,(1−l²)/2,(1+l²)/2).

The thermal construction gives ‖uᵢ(t)−vᵢ‖²_D → 0 from either side. The squared norm is the relative entropy of a vacuum displaced by the **individual difference**. It contracts under restriction. The shifts act on local Weyl tests by continuous real linear phases in the vacuum one-particle norm. Thus they define distributions on smooth compact spacetime tests, solving the wave equation because tests in the image of the wave operator represent zero. This uses the full local free field identification.

## Why the rim is controlled

Fix one observer's flat rest coordinates (T,x) and central ball of radius R. All six tips have |m−1/2|+|r| below .154. Choose R<b<L so even the closed concentric diamond of radius L lies inside D. Smooth w=uᵢ(t)−vᵢ by averaging translations with a nonnegative unit-integral smooth kernel supported within this margin. Every translated L diamond still lies inside D. The smoothed shift wε costs at most ‖w‖²_D there. Indeed average the means, apply convexity of the quadratic cost on each finite family and use vacuum translation invariance and restriction for each translate. Then exhaust the diamond.

For each smooth solution cut off both Cauchy data outside a neighbourhood of the closed L ball, still inside D. Extension by zero and finite propagation preserve the solution on that diamond. The [smooth coherent cost formula](current_ball.md#two-independent-routes-to-the-derivative), with Fₗ=(L²−|x|²)/(2L), gives

    π[(L²−b²)/(2L) ∫_{B_b} (|∂T wε|²+|∇wε|²) + L⁻¹ ∫_{B_b} wε²]
       ≤ K_L(wε) ≤ ‖w‖²_D.

Weak compactness in H¹(B_b) × L²(B_b) gives limiting Cauchy data. Their solution agrees with w as a distribution inside the b diamond. Indeed compact interior spacetime tests pull back to smooth compact Cauchy tests in B_b by finite propagation, and convolution tends to w distributionally. Lower semicontinuity gives the same bound for w. No global extension of the rough shift is required.

Thus the data of uᵢ(t) converge **strongly** to those of vᵢ there as t→0. This includes L² convergence on the rim by the trace estimate obtained from R∮w²=∫(3w²+2w x·∇w) on B_R and smooth density.

## Separate bulk and surface limits

For smooth data define J_R=2π∫ F_R [(|∂T w|²+|∇w|²)/2−Δ(w²)/6] and E_R=(π/3)∮w². Integration by parts gives J_R=K_R−E_R since F_R vanishes on the rim, ∂ₙF_R=−1 and ΔF_R=−3/R. Use this continuous quadratic extension for the vacuum-subtracted integrated comparisons, equivalently smooth the covariance difference locally before taking coincidence and removing the smoothing. Interior convolution converges in the smaller ball's energy norm by continuity of free wave evolution and translation.

Since Σsᵢvᵢ²=0 and Σsᵢ dvᵢ⊗dvᵢ=dl⊗dl with dl null, both limits follow on each fixed ball.

    Σᵢ sᵢ E_R(uᵢ(t)) → 0
    Σᵢ sᵢ J_R(uᵢ(t)) → 8π²R⁴(∂T l)²/15 = S′(0).

A unit constant plateau instead contributes zero bulk and 4π²R²/3 on the rim. This check matters even for a smooth signal.

**2b · Scope.** This supplies an integrated matter comparison conditional on the field and algebra. It gives no pointwise stress bound, detector variance or finite-setting convergence rate. The [gravity inference](shared_metric.md) still requires physical admission of the path on v4, identification of the moving regions and an independent fixed-proper-volume stationarity premise.
