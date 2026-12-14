# A receiver can still distinguish the prepared routes on the complete chart

**With the stated source and vacuum controls, both separate receivers must violate the classical cosine bound.** This is a prediction for an experiment on every compatible complete chart. The [recorded Level 202 contacts](seam_extent.md) supply neither a route eraser nor a measured vacuum. They do not establish photon production.

[Exact finite currents](seam_extent.json) · [Bounds](route_bound.py) · [All stops](route_bound.json) · [Independent oscillator check](test_route_bound.py) · [Original ten-face comparison](light.md)

## 2a · What to record

Use the [same nine exchanges, direct arm, background subtraction and calibrated phase](light.md#separate-experiment-with-two-routes) with equal route amplitudes, no surviving mark and identical final stocks. The launch and each programmed write excite the quantized free field. Count the free step after every exchange or wait. Stop 0 is the end of that ninth step. Stop 2 adds two more free steps and was chosen after inspecting the original experiment. No proper time is inferred.

On fresh copies measure the two arms separately. Record their electric difference Δ in thirds of e and subtract their midpoint in the interference experiment. At the receiving pair compare the raw cosine means of this centred reading at λ and 2λ, conditioned on the source's destructive output D. Divide each by the corresponding centred vacuum cosine measured in separate trials. Call the ratios C₁ and C₂ and form W = (1+C₂)/2 − C₁².

Every classical mixture of displaced copies of this same vacuum gives W ≥ 0, the variance of a cosine after removing vacuum noise. The route difference d has mean occupation N = ‖d‖² and overlap r = exp(−N/2). For the coherent comparison [the oscillator identity](light.md#what-one-receiving-pair-can-distinguish) gives

    W = −r [cos(v) − cosh(y)]²/(1−r)²,     v = λΔ/2.

Here y is the corresponding imaginary quadrature argument. Its magnitude only strengthens the exclusion. Replacing r by −r gives the complementary output. Leaving the route marked and unread gives zero.

The table gives **lower bounds on −W**, rounded down, for the original λ = 1/(2σ) and the fixed λ = 1/3 per electric third. The latter needs only the vacuum cosines. σ² is the receiver vacuum variance. Only S0 and S1 have bypasses disjoint from the receivers.

| [Trial](seam_extent.md) | N interval | Original 0 | Original 2 | Fixed 0 | Fixed 2 |
|---|---|---:|---:|---:|---:|
| S0 | .307749–.448751 | .0001177 | .0000176 | .00149 | .000224 |
| W0 | .169110–.245916 | .0000198 | .0000023 | .000254 | .0000296 |
| S1 | .311552–.437017 | .0000854 | .0005125 | .00108 | .00650 |
| W1 | .121028–.175404 | .0000046 | .0000140 | .000059 | .000178 |

For fixed λ the two vacuum cosines exceed .63 and .16 since σ² < 8.1. If each of the four raw means has absolute error ε ≤ .00001, each ratio changes by at most L(b) ε with L(b) = (1+1/b)/(b−ε) at its vacuum floor b. Thus the W error is below 36ε using L(.16)/2 + L(.63)(2/.63+L(.63)ε). This resolves both S signs at stop 0. The budget assumes exact midpoint, gain and herald phase. Sampling precision and losses require separate checks.

## 1 · Why unmeasured distant faces cannot reverse the result

Assume the complete [area-weighted field step](../../../../reciprocal_seam/SPEC.md#material-repair-and-booked-measurements), its inherited oscillator vacuum at κ = 18, fixed central fields and no additional excitations. Write A for the diagonal areas, C for oriented seam-by-face incidence, B = C A⁻¹ᐟ² and Φ for area times magnetic field. Across all compatible charts B has squared singular values k ≤ 9 by the corner identity 18A − 2CᵀC = TᵀT, where T counts each owner’s corners on each face. Track the difference currents in rational arithmetic. Starting from zero fields, include the initial write with the first pulse. After adding each pulse update

    ψ ← ψ − E/3,   Φ = Cᵀψ,   χ ← χ + A⁻¹Φ/3,   E ← E + C A⁻¹Φ/3.

Start ψ at zero and χ at ±3 on the routed face so Cχ equals the sum of the nine pulses before propagation. Therefore E = Cχ **at the final stop**. Both sides of every seam entering a curl are in the [paired cones](seam_extent.md). This also certifies reductions of ‖ψ‖ by adding any tested compact vector in ker Cᵀ. The replay verifies each reduction exactly and needs no convergence claim.

For Bv = √k u, k > 0, let ξ = vᵀ√A χ and p = vᵀA⁻¹ᐟ²Φ = √k uᵀψ. With ν² = k(1−k/36), the [oscillator amplitude](../../../../reciprocal_seam/openwave/row_04/quantum_flight/PROOF.md) is (νξ + i(p−kξ/6))/√(36ν). Its squared magnitude is f(k) Z/36 with f(k) = k/ν and positive weight Z = ξ² + p²/k − ξp/3. The total weight is bounded above by M₀ and its first moment is exactly M₁, with

    M₀ = χᵀAχ + ‖ψ‖² − χᵀΦ/3
    M₁ = ‖E‖² + ΦᵀA⁻¹Φ − EᵀC A⁻¹Φ/3.

For σ² use weights (uᵀe)² for unit receiver seam e, M₀ = ‖e‖² after any certified reduction, M₁ = ‖Bᵀe‖². Add any missing weight at zero. The chord and Jensen bounds for concave f on [0,9], f(0) = 0, give

    2g M₁/√27 ≤ X ≤ g √(M₀M₁/(1−M₁/(36M₀))).

Use g = 1/36 for X = N and g = 9 for X = σ². Integer square roots round outwards. With N ≤ U and 0 < z ≤ v² < 1, the table uses

    −W ≥ (1−U/2) [(z/2)(1−z/12)]²/(U/2)².

This follows from cosh(y) ≥ 1, the fourth-order cosine bound and r ≥ 1−U/2. Free rotation preserves N. The replay uses the exact Δ records through stop 12. It leaves the precise overlap and the imaginary quadrature undetermined.

For a separately supplied [ideal inclusive all-mode splitter](light.md#separate-experiment-with-two-routes), P(D) = (1−r)/2 > .029 and P(one quantum anywhere | D) ≥ 1−3(1−r)/2 > .663 on all four trials. The local cosine test alone does not count those quanta. The zero-write controls have no programmed detour or dark herald.

## Replay

Run from the repository root using the [pinned chart extract](seam_extent.md#replay).

~~~sh
b=model.candidate_laws.reciprocal_seam_v4.openwave.slice202.bosons
.venv/bin/python -B -m "$b.route_bound"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$b.test_route_bound"
~~~
