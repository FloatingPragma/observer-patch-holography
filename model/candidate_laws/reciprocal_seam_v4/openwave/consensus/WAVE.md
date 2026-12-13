# A mass coefficient in a field reconstructed from local arrivals

**The same observers can measure a nonzero term in a discrete wave equation using v4 unchanged.** On the neutral path that term predicts the relative frequency of two spatial patterns. A common shift in energy carried by the excitation remains invisible. These are two different notions of mass.

[Calculations](wave.py) · [Predictions](wave.json) · [Tests](test_wave.py) · [Path and recoil](RECOIL.md) · [Reference ambiguity](PORT.md)

## The observable

Use the same single upper on the [457-holder path](../local_energy/binding.json), the same reference u and the same four launch phases as in the recoil test. The terminal load probabilities recover the complex response to a spatial preparation v relative to u. At edge j subtract the right response from the left response just **before** its visit in sweep n. Call this observable qⱼ(n). Use fresh copies at every stop. For the local check take v proportional to a sharp source minus its uniform component, separately at path indices 0, 228 and 456. This requires the stated coherent preparations, terminal load detectors, common phase settings and matched visit records. Only the contacts come from the archive.

**An independent calibration.** Prepare a sharp upper at 1557807087. After one matched count 1557807085 detects it with probability p = 1/2. The first edge has already acted and the second has yet to act. Thus p = |b|², and the coefficient below is **4(1−p)** with uncertainty at most 4ε for an absolute probability error ε on the stated gate family. For an independent phase reading use the localized variation at the first holder. At launch all amplitudes beyond that holder are equal. Before edge 2 first acts its difference is b times the incoming edge 1 difference, since other visits there have acted on equal amplitudes. The measured ratio q₂(0)/q₁(0) gives .5 + .5i. Its argument supplies the rotation in the local equation. This predicts the gain in the other two launches and the beat measurements without using their outcomes.

## From one visit to a wave equation

For 0 < g ≤ π/2 put s = sin g, α = π/2 − g and b = (1−exp(−2ig))/2 = s exp(iα). When j is visited its difference becomes exp(−2ig) qⱼ. Each neighbouring visit adds b times its own incoming difference. A later neighbour acts within this sweep, an earlier one in the next sweep. No other visit touches either end. Hence

    qⱼ(n+1) = −exp(2iα) qⱼ(n)
             + b [Σ later qₗ(n) + Σ earlier qₗ(n+1)].

Use the integer h of the [mode derivation](RECOIL.md), increasing by one along the path to a later edge and decreasing by one towards an earlier one. Label edge reports by τ = 2n + hⱼ. The two visits bracketing the next neighbour reports now have labels τ and τ+2. This is a translation between visit numbers. At a given edge two label units correspond to a sweep of seven matched counts. The label gives no proper duration between different holders.

Define φⱼ(τ) = exp(−iατ) qⱼ(n). At either missing end use zero. The only coefficient left is s.

    φⱼ(τ+2) + φⱼ(τ) = s [φⱼ₋₁(τ+1) + φⱼ₊₁(τ+1)].

The staggered equation uses one parity of the grid. Its formal zero-wave-number frequency squared in half-sweep difference units is 2(1−s). For a variational statement eliminate the intermediate layer. Let A be the adjacency of the N−1 path edges. Restrict to one parity of j and denote by Φₙ the reports with the same τ, advancing by two between n and n+1. Then

    K = 4I − s² A² = 4(1−s²)I + s²(4I−A²)
    Lₙ = ½ ‖Φₙ₊₁−Φₙ‖² − ½ ⟨Φₙ,K Φₙ⟩.

Indeed applying the recurrence twice gives Φₙ₊₁ + 2Φₙ + Φₙ₋₁ = s² A² Φₙ. Varying the real and imaginary parts at an interior stop in the sum of L gives precisely that equation. This includes the boundary terms of A². Restrict solutions to those compatible with the original staggered equation and the measured initial data. The action describes the reconstructed free differences, loses the uniform mode and has an arbitrary overall normalization. It gives no independent calibration of stress, spacing or time.

**The mass coefficient in this action is 4(1−s²) = 2** in the sweep convention. It is the zero-wave-number intercept of the discrete squared frequency. In the first equation the corresponding staggered coefficient is 2(1−s) ≈ .585786. The frequency tending to π/2 per sweep is the intercept of the *rotated* phase. For a standing mode k the rotated sweep frequency Ω = E + 2α satisfies

    4 sin²(Ω/2) = 4(1−s²) + 4s² sin² k.

The intercept is an extrapolation. There is no k = 0 difference mode on the finite open path. The uniform upper has q = 0. The calibrated phase rotation is part of the chosen field description. None of these quantities is an energy to create an upper from a vacancy.

## Does it predict a different instrument?

Compare two modes j and N−j directly, replacing the uniform reference by the first mode in the four settings. Let zₐ be the complex cross term at address a from the two probability differences. The ratio of the second to first cross term between stops is common across nonzero addresses. Multiply each final zₐ by the conjugate unit phase of its launch value and sum. Divide by the total launch visibility Σ|zₐ|. From the mode equation, the **negative argument** of this measured number gives

    Δⱼ = 4 asin(s cos(jπ/N))   modulo 2π,    1 ≤ j < N/2.

The indicated branch runs from zero to 2π. The two pattern profiles are supplied from the calibrated gate. Their one-sweep beat comes from the load reports. The gain s from mode 1 predicts the three other beats. This is a consistency test with the law known.

| Mode pair | Visibility | Beat in radians per sweep |
|---|---:|---:|
| 1 and 456 | .636708 | 3.141498 |
| 76 and 381 | .749977 | 2.638280 |
| 114 and 343 | .802615 | 2.098362 |
| 152 and 305 | .836142 | 1.451467 |

For fixed calibrated launch phases and visibility V the change of the complex ratio is bounded by √2 Nε/V at per-frequency error ε. A retained mark of which pattern was sent removes the interference. The local test uses the complex ratio above and checks overlapping neighbourhoods on fresh copies. Across 16 sweeps all edges of the matching parity have records at labels 4 through 17. The alignment is constructed from visit numbers. All three localized launches give action residuals below 4 × 10⁻¹⁵. The incoming neighbour sum is nonzero above 10⁻¹⁰ in 286, 541 and 276 comparisons respectively. Substituting unit gain in the staggered equation gives discrepancies above .21 on each. A whole transfer g = π/2 gives zero mass coefficient and passes unit gain. Changing g to π/6 gives coefficient 3. Both changes are controls. The direct small-tree test covers all 24 orders of four edges.

## Would a different exchange strength restore the continuum formula?

For **every** 0 < g < π/2 the same resonance condition gives, with t = tan g,

    cos k = cos(E/2) − sin(E/2)/t
    E = a k² + b₄ k⁴ + c₆ k⁶ + O(k⁸)
    a = t,    b₄ = −t/12 − t³/4,    c₆ = t/360 + t³/12 + t⁵/8.

An exact relation E(E+2M) = v² k² with constants M and v would require c₆ = 2 b₄²/a. The [symbolic check](test_wave.py) gives **c₆ − 2 b₄²/a = −t/90**. No change of strength or constant rescaling of this ruler and clock removes the discrepancy. A different independently derived momentum or continuum limit would be a different test. There is no reason here to retune the registered exchange.

[Replay](README.md#replay) uses `wave` with the [recoil manifest](RECOIL.md).
