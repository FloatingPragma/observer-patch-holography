# Can a pulse distinguish the scalar actions that agree in one vacuum?

**Yes, if the same field is identified on two independently calibrated curvatures.** On the prepared scalar construction a pulse has no interior response. On the first background a minimally coupled scalar with mass coefficient 2 gives the same answer. On the second it predicts a signed response near −1.006. The test needs neither a gravitational pull nor a mass assigned to a catalogue entry.

**The physical calibration remains open.** Here independent triggers set the gain by construction. Sharing a field choice between the triggers changes the comparison and can defeat *every* single gain with the same delays. This supplies a control before interpreting a change of gain as geometry.

[Sign records and controls](two_tails.json) · [Replay](two_tails.py) · [Independent checks](test_two_tails.py) · [Algebra and interval proof in Lean](TailCoupling.lean) · [Pressure alternative](coupling_choice.md)

## 2a · One signed return, two trigger settings

Use the [six registered homes](../row_28/pair_chart.md) of Level 202 group 4077605815, radius 13,952. The receipt includes the verified manifest digest. At home pair 24 read the joint neutral odd sign after five continuing writes. Keep the answer on every launch. The four pilots give a rate k·X, where X=(m,r) reports the two difference modes. Use the **same** gain unit s=√D₀ in both fields, with D=k₀²−|k⃗|² and D₀ the value at f=0. At r=0 mix the uniform vacancy and the isotropic two-mode pilot with weights 1−m and m.

Separately run [two prepared colour paths](../row_28/guide_current.md) of 104 holders each. E50…E53 and D50…D53 read local X and Y signs on fresh trials. A sweep is two continuing records. Reverse E's launch phase and take the difference of the cross products XᴱYᴰ+YᴱXᴰ. The resulting h(n)=2 Im Wₙ equals −1 at one sweep and exactly zero at every integer n≥2 before the ends matter. This follows from the equal-lag power series, independently of any trigger. The [angular pulse experiment](../row_27/angular_pulse.md) describes the sign convention.

Choose increasing m as the comparison orientation. At r=0 all directions have the same delay. Centre the early and late preparations at m=15/32 and 17/32 with half-width 1/64 each. Supply N=64,128,256 sweeps per delay unit. The central lags are 4,8,16. Every lag contributing to the two windows is at least 2. Apply independent trigger bits to the two ends, retaining failures as zeros. With A=k·X/s, the sampled response is

    Z_N = 2 N² A(early) A(late) h(n).

The [ordered field convention](../row_28/current_field.md) has point kernel N² A₁A₂ Wₙ/(4π) on the delay grid. Thus Z is 8π times twice the imaginary part, with the later insertion first. It is the retarded kernel times 8π for P G = +δ_g, P=□g−F. The direct flat light-cone term of G has negative sign in this convention. All tests use positive waits. Complex conjugation reverses the comparison order.

| Field | Early click | Late click | Max absolute central Z_N | Z₁₂₈ after .01 rad phase offset |
|---|---:|---:|---:|---:|
| 0 | .025019 | .028355 | <10⁻¹² | −.92034 |
| −1 | .030856 | .034970 | <10⁻¹² | −1.39986 |

These are simulated means. The phase control detects leakage from the real response. The test of lag one checks the sign. Neither simulates a massive field. The exact interior null holds under refinement with longer paths. For smooth positive timing windows of unit integral all contributing pairs remain separated. The same argument works with sufficiently small spatial smearings because the projected delays stay apart. This avoids inferring continuum point values from a single finite pair of stops.

## 2b · Which extra premise would select the action?

Assume the delays and gains describe **one** canonical field in g=A⁻²η with a common interval unit, and assume its equation comes from

    I = −½ ∫ √|g| [(∇Φ)² + F(R) Φ²] d⁴X,      R = scalar curvature.

Here η has signature (−+++). The [affine metric identities](../row_28/AffinePatch.lean) give sectional curvature H²=D/s² and R=12H². A sharp local pulse in four dimensions then tests δ=F(R)−R/6. This is the de Sitter specialization of [Huygens' principle for a scalar](https://arxiv.org/abs/1206.0239) with [curvature coupling](https://arxiv.org/abs/1901.00556). The following local calculation supplies the normalization and a finite window that can distinguish zero.

For timelike pairs put x=H²[(Δm)²−|Δr|²]/(4 A₁A₂)>0. In the normal neighbourhood set y=−x. Differentiation gives (∇y)²=H²y(1−y) and □y=2H²(1−2y). The direct term of 8πG is −H²δ_Dirac(y) on the future cone, fixed by the flat normalization. The change from F=R/6 to F=R/6+δ contributes H²δ δ_Dirac(y) there. Applying P to the regular interior term times θ(−y) contributes −H²Z(0) δ_Dirac(y). Cancellation away from the vertex requires Z(0)=δ. In the interior this leaves

    x(1+x)Z″ + (2+4x)Z′ + (2+δ/H²)Z = 0,
    Z = Σ Tⱼ,      T₀ = δ,
    Tⱼ₊₁ = −x [1 + δ/(H²(j+1)(j+2))] Tⱼ.

The regular solution is unique. The tests compare the series with the hypergeometric function. Thus a null on arbitrarily short strictly timelike windows implies δ=0. Take the refinement limit for each pair, then shrink the widths and the separation together so x_max tends to zero. Conversely at δ=0 there is no tail. For a **single** finite pair of windows suppose |δ|≤4. Throughout each pair use q=x_max(1+2/H²). The receipt bounds x from the longest separation and smallest positive gains. Then

    |Z−δ| ≤ q |δ|/(1−q).

Here q<.027. The same bound holds for the positive normalized average since the error is uniform. The predicted absolute response is at least .9725|δ| in field 0 and .9790|δ| in field −1. This finite bound assumes the calibrated operator describes that response including any readout error. The infinite sequence of nulls needs no prior bound on δ.

For F=M²+ξR with **common coefficients**, R₀=12 and R₁=18.050454 give two independent equations. Two exact nulls force M²=0 and ξ=1/6. At R₀ alone every M²=2−12ξ works. At R₁ the choices (2,0) and (−2,1/3) give central Z=−1.005955 and +1.003484. M² is a signed equation coefficient in these units. A common unknown scale preserves the exact identification. Separate scale choices could erase the curvature difference.

Under exact geometry and .001 total normalized error about zero per window, the [finite bounds](TailCoupling.lean) give |ξ−1/6|<.000339 and |M²|<.00510. This is a required precision, not a sampling claim. For example, with exact clocks and gains, local sign probability error u changes h by at most 2[(4+4√2)u+16√2 u²] from the two profile norms. The multiplier of h is below 67,250 here. Even u=5×10⁻¹⁰ would use most of that error budget. The exact null of the specified turns avoids that statistical cost in the mathematical construction.

## The action on a continuous family

Two curvatures leave a loophole. Add (R−R₀)(R−R₁)/4 to F. Both pulses are unchanged at the endpoints, but F′ and hence the stress from metric variation change there. The **same two preparations** can test the whole interval if randomization is physically admissible.

Draw field −1 with probability t independently on each fresh trigger, independently of X. Then k(t)=(1−t)k₀+t k₋ and the supplied metric has

    R(t) = 12 + 5.484899 t + .565555 t².

At t=1/2 the alternative predicts Z≈−2.28233. The exact guide null persists at every t since its sign already vanishes before triggering. If all these gains describe the relevant metrics, continuity covers the interval. A single differentiable F must equal R/6 there and have derivative 1/6 even at the endpoints. This fixes the Φ² curvature contribution to first metric variation on this family. The [Lean proof](TailCoupling.lean) checks the interval and derivative inference, the two-coefficient algebra and the stability estimates. The wave calculation and physical identifications are separate. Finitely many noisy tests alone give no derivative bound for arbitrary differentiable F.

The same first-variation argument covers smooth scalar potentials made by contracting curvature tensors without derivatives, restricted to maximally symmetric backgrounds. In an orthonormal frame every background Riemann factor there is a multiple of the antisymmetrized metric product. Replacing one factor by a variation leaves only its scalar trace, fixed by varying the constant curvature. A contraction with one volume form vanishes by the cyclic identity. Terms containing derivatives of curvature, kinetic couplings and pure metric terms are outside this argument. For example a term proportional to (□R)Φ² vanishes on every constant-curvature background and can change stress under nonuniform variation.

## Does pooling produce one gain?

At t=1/2 keep the two trigger preparations independent conditional on their field labels. Compare drawing the field once for both endpoints with drawing it separately. Use each sign of rᵧ=3/16 at m=1/4 and 3/4, with other components zero. All four early-to-late comparisons are timelike under the proposed delays. Call the two by two table of joint clicks J. Any gain product at those endpoints requires det J=0.

* Separate fields give rank one. The cross ratio J₊₊J₋₋/(J₊₋J₋₊) is 1.
* The same field at both ends gives cross ratio 1.00042822 and determinant 1.94015×10⁻¹⁰ with **identical one-end rates**. An absolute tolerance u=5×10⁻⁸ per joint entry excludes factorization around these computed means since u ΣJ+2u² is smaller than the determinant.

This rejects a factorized gain with fixed delays for that protocol. It does not exclude a metric with correlated detectors, other delays or a field with several channels. The [random-stop weight](../row_28/pair_chart.md) even supplies equal curvature in the two panels. Changing a trigger multiplies an already vanishing interior sign. It cannot establish which gain measures a physical interval. A new comparison must independently tie the scalar field, clock and geometry together. On a single physical vacuum, a [local variation with endpoints fixed](inside_metric.md) or a [pressure comparison](coupling_choice.md) could decide the coefficient.

This result concerns a prepared scalar action. It yields neither a measured change in curvature from matter, a stationary area at fixed proper volume, a gravitational strength, nor a particle rest mass. Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.two_tails` from the repository root.
