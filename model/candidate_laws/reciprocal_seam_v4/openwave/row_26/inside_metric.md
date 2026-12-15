# What is the smallest metric change that distinguishes the stresses?

**One local comparison on one vacuum would suffice for the coefficient of RΦ².** Keep the sender and receiver unchanged. Alter the clock and length scale only where their outgoing and incoming light cones meet. Measure whether a sharp signal leaves an interior response. The result even separates the ordinary curvature term from an arbitrary finite number of derivatives of curvature.

**What v4 supplies so far.** A [phase on one intervening holder](inside_sign.md) changes the signed reading at all three measured delays. A remote phase gives zero. The physical identification of an intervention as a change of metric is open. This page computes what such an intervention must do. It makes no inference from simply weighting the recorded endpoints again.

[Conditional predictions](inside_metric.json) · [Calculation](inside_metric.py) · [Checks](test_inside_metric.py) · [Triangular inversion in Lean](InsideMetric.lean) · [Two-background comparison](two_tails.md)

## 2a · What the observers could compare

Use the early and late [colour signs and independent triggers](two_tails.md) from the field-0 panel of Level 202 group 4077605815. The archive identifies the homes. The guide, triggers, pulse preparations and mappings to delay are supplied experiments. The endpoint comparisons use the same states of the apparatus, including the same trigger gain and phase convention, with the intervention on and off. No reading is conditioned on a return.

Let A be the calibrated five-write gain at field 0. In the conditional metric g=A⁻²η with η of signature (−+++), A=αm+**β**·**r**, α²−|**β**|²=1, R=12. The two endpoints have r=0 and m=15/32 and 17/32. X denotes the later endpoint, Y the earlier. Their null cones intersect at m=1/2 on the sphere of coordinate radius 1/32. The test is local to this diagram. Identifying its points with agreed events in the reconstructed spacetime still needs an independent comparison of clocks and ranges.

Use a smooth fractional variation A_t=A(1+t v) supported in |m−1/2|<1/64 and |r|<1/8. Take the prescribed v on a neighbourhood of the whole intersection, for example |m−1/2|≤1/128 and |r|≤1/16. For timing windows of half-width 1/256 about the two endpoints every intersection stays inside this plateau. Hold the endpoints fixed. Compare the early and late signs under this variation in the **same** scalar operator. Subtract the response at t=0 and take the right derivative in t.

One can implement the *programmed gains* without negative probabilities. If A₁ is the gain in the other incoming field, choose that trigger with probability t v A/(A₁−A) at the calibrated preparation. On this support A₁−A>.103. For the four nonnegative profiles below, tapered by a cutoff between zero and one, this probability stays below .247 for 0≤t≤.01. This varies settings as a function of the known coordinates. It gives neither an unconditional linear detector on arbitrary unknown launches nor a physical mechanism coupling an interior trigger to the signal. A change of data processing with no change to the paths leaves the endpoint signals identical for every t.

## 2b · Why the interior alone matters

Test a common canonical scalar with potential F(R,□R,…,□ᴺR)Φ²/2. Hold the kinetic operator, local subtraction and detector conventions fixed. Assume the [unperturbed comparison](two_tails.md) has fixed F(12,0,…)=2. Write B=□g and cⱼ for the partial derivatives of F−R/6 with respect to BʲR at this background, j=0,…,N.

For P=□g−F and Φ=Aψ, the [conjugated equation](../row_28/AffinePatch.lean) is P(Aψ)=A³(□η−V)ψ with V=(F−R/6)/A². The retarded inverse satisfying PG=+δ_g has kernel A(X)A(Y) times the flat inverse with potential V. Differentiate at V=0. Between fixed endpoints the derivative of that inverse is G₀ V̇ G₀. Each flat factor is −δ(Δm−r)/(4πr) at positive lag. Integrating the product over the intermediate coordinate cancels the two radial denominators. The time and radial delta functions leave a factor 1/2 and a uniform angular mean on the intersection sphere. With the normalization Z=8πG this gives

    Ż = A(X) A(Y) ⟨ A⁻² Σⱼ cⱼ Bʲ Ṙ ⟩sphere,
    Ṙ = 2R v + 6 Bv.

The second equality follows by varying R=6A□ηA−12(∂A)². B and its metric variation kill constants, so (BʲR)˙=BʲṘ here. The derivative assumes smooth compact changes and retarded propagation. A positive normalized average over the separated time windows preserves the formula by averaging the corresponding spheres.

### The shortest test

Take **v=1 on the plateau**. Then Ṙ=24 there. Every higher derivative vanishes, regardless of N. The central slope is **23.9112 c₀**, and the coefficient stays positive over both windows. One exact null would fix c₀=0, hence ∂F/∂R=1/6, without assuming the same scalar field on a second complete spacetime. A local error bound on the *slope* propagates by division. One finite amplitude requires an independent bound on the nonlinear remainder.

For a compactly supported metric variation the change in the disputed matter action is proportional to ∫√|g| U Σ cⱼ Bʲ δR, where U is the difference in calibrated field variances. Integration by parts moves B onto U. If BU=0 throughout the tested region, **only c₀ matters for that stress comparison**. This is the purpose of the [harmonic preparation](harmonic_stress.md). Generic waves need further controls. Entropy boundary conventions require a separate check.

### What additional profiles resolve

On the plateau use v=A^q. Direct differentiation gives Bv=λv with λ=q(3−q). Define L_q=A(X)A(Y)⟨A^(q−2)⟩>0. Then

    Ż_q = 6(4+λ) L_q Σⱼ cⱼ λʲ.

Distinct λ except −4 give polynomial interpolation. N+1 such profiles determine all N+1 coefficients. Finite timing windows retain a positive averaged L_q for each row. This tests the assumed metric intervention without requiring a derivative estimate at one point of a noisy curve in curvature space.

| q | λ | coefficient of c₀ | of c₁ | of c₂ |
|---|---:|---:|---:|---:|
| 0 | 0 | 23.91120 | 0 | 0 |
| 1 | 2 | 18.42582 | 36.85164 | 73.70328 |
| −2 | −10 | −135.92965 | 1359.29651 | −13592.96509 |
| 4 | −4 | 0 | 0 | 0 |

For N=2, exact calibration and central slope errors bounded by ε, the three inferred coefficient errors are below .042ε, .040ε and .0045ε. The last row is a control. It changes the prescribed interior gain while leaving R stationary there. A response would challenge the identification of the intervention, the operator family or the subtraction.

As a separate point check use v=(m−1/2)^(2i+2). Terms j<i vanish and j=i has coefficient 6(−1)^(i+1)(2i+2)! A(X)A(Y)⟨A^(2i)⟩. These are the highest time derivatives acting on a zero of that order. Thus the system is triangular with nonzero diagonal. The [Lean file](InsideMetric.lean) proves the finite inversion and error propagation given these entries. Numerical tests differentiate the curvature independently and compare the angular integral to its primitive. Finite gates can mix the entries of this second test.

These results fix a part of a matter action **conditionally**. They leave open the existence of a shared physical intervention, other kinetic or tensor couplings, fixed-volume stationarity, the metric action and its strength. Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.inside_metric` from the repository root.
