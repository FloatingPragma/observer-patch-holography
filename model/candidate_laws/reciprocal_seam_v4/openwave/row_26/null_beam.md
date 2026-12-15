# How little information would predict a change of area?

**On a specified scalar beam, compare just the two ends of a causal interval.** The fractional change in their field correlation divided by 60 gives the whole region's entropy slope. This cancels the common detector gain. A measurement on a single longitudinal field mode can independently predict the same slope. Each result relies on the spatial profile of the beam. A transverse control can catch a false identification.

**The remaining gravity test is independent.** For these preparations fixed-volume stationarity would require the area's entropy contribution to equal the negative of that slope. The calculations below supply the matter side on the constructed field. They do not measure area or establish stationarity.

[Receipts](null_beam.json) · [Calculation](null_beam.py) · [Independent checks](test_null_beam.py) · [Finite algebra in Lean](NullBeam.lean) · [Optical prediction](../row_27/beam_optics.md) · [Physical requirements](shared_metric.md)

## 2a · Three profiles from observer comparisons

Use the [five-write calibration](harmonic_stress.md) of homes 1359201950 and 1359201945 in group 4077605815, Level 202 radius 13,952. The receipt verifies the release manifest. The archive supplies the contacts. On separate prepared [v4 colour guides](../row_28/guide_current.md), holders E1538…1541 and D1538…1541 report local signs on fresh copies. Each path has 3,080 holders. Each sweep costs two continuing records, including waits. Use the paired real and imaginary responses before either end can return a signal. Pulses, paths, angular correspondence and clock alignment are supplied.

Write A=αm+**b**·**r** for the field-0 gain, A★ its value at m=1/2, r=0, and x the first transverse coordinate. The covector of l=A−A★−x is null since α²−|**b**|²=1 and the x axis is perpendicular to **b**. Choose these three real displacement profiles for the flat field ψ=Φ/A on a neighbourhood of the region.

    f = l,        g = (1−l²)/2,        h = (1+l²)/2.

On arm I randomly choose f or g with equal probability and amplitude ±√(2t). On arm II use h with amplitude ±√t. Use a fair sign on each whole displacement. Keep every trial. The regional observer has neither the sign nor the choice of profile. Write δ for the difference I minus II of right derivatives at t=0. The fields use the same vacuum reference. Reversing the arms reverses the signed prediction.

At two comparison points labelled by l and r the difference in flat correlations is

    K(l,r) = f(l)f(r)+g(l)g(r)−h(l)h(r) = −(l−r)²/2.

Thus the change of variance is zero everywhere. Taking one derivative at each end gives dl⊗dl, nonzero and trace free. Three fixed real profiles are minimal to reproduce this covariance by signed sums of profile products. At any three distinct samples its determinant is −[(l₁−l₂)(l₁−l₃)(l₂−l₃)]²/4. Two profiles have rank at most two. This statement concerns the six comparisons together.

### Which part is already read on the guides?

Use the [harmonic experiment's 30 directions](harmonic_stress.py) and their positive quadrature weights. Write l=α(m−1/2−**n**·**r**), with **n**=(**e**ₓ−**b**)/α. In the **linear drive** multiply the angular weight at ν by 1+3z+5(3z²−1)/2 for z=ν·**n**. This signed polynomial reproduces evaluation at **n** through angular degree two. The quadrature is exact through degree four. Vacuum angular weights remain positive. The [scalar limit](../row_28/current_field.md) requires independent directions under refinement.

For directional delay u=m−ν·**r**−1/2 use the measured imaginary contact h₁=−1 and its vanishing successors. The induced centred difference with mesh 1/N takes u, u²/2 and u³/3−u/(3N²) to 1, u and u². The correction removes a known discretization error before the comparison. Omitting it leaves diagonal error −α²/(3N²). Use three neighbouring grid points for exact interpolation of the resulting quadratics. Smoothly taper the drive outside |u|≤1/4, corresponding to the unshifted delay band [1/4,3/4]. Local waves admit compact Cauchy extensions beyond the diamond. The reconstructed displacement is a linear response. Implementing the exponential controls, or reading the actual oscillator probabilities on a finite v4 guide, requires additional apparatus.

For the common vacuum reading, rotate the polar axis along the displacement between tips. Use N/4 uniform polar bands, the real ordered guide return with adjacent weights (1,2,1)/4, and linear interpolation in sweep lag. Multiply by N²/(4π) and the common endpoint gains. This reading uses no interval denominator. The [two-end gain control](two_tails.md) matters. Both readings must have the same multiplicative factor. A change of trigger statistics, phase, additive background or gain between arms can spoil the result.

## The regional prediction and its check

Take a flat diamond of half-duration R in its own rest frame. Let λ be the time derivative of l in that frame. The tips differ in l by 2Rλ. The [regional entropy argument](current_ball.md#two-independent-routes-to-the-derivative) uses the local conformal scalar algebra, untagged displacements, common subtraction and the controlled limit of finite restrictions. For this difference the term in squared field cancels pointwise. The flat normal stress is the constant λ² and the entropy slope Y is

    Y = 2π ∫ (R²−|r|²)/(2R) λ² d³r = 8π² R⁴ λ²/15.

This holds on the ball |r|<R. Denote the earlier and later field comparison by C with common gain factor G>0. The continuum zero-smearing limits at these separated tips give

    C₀ = −G/(16π² R²),        δC = −2G R² λ²,
    Y = δC/(60 C₀).

The [Lean proof](NullBeam.lean) checks the mixture, rank, finite differences and ratio given the displayed physical premises. Validity of the regional algebra and continuum identification remains a separate question.

In the supplied unit de Sitter geometry take static radius a=1/8. The three observers share a central event and use local velocities v along x, positive with increasing A. Each marks geodesic tips at proper offsets ±atanh(a) on its clock. In the [flat frame of the diamond](tilted_cap.md) the speed is w=v/√(1−a²), R=aA★/√(1−γ²a²), γ²=1/(1−v²), and λ²=(1−w)/(1+w).

| v | Regional slope Y in nats per t | Relative error of the two-tip prediction at N=512 | N=1024 | N=2048 |
|---|---:|---:|---:|---:|
| 0 | .00009242593 | −.0006385 | −.0001595 | −.0000399 |
| +.6 | .00002317703 | −.0010307 | −.0002615 | −.0000650 |
| −.6 | .00038204107 | −.0010307 | −.0002615 | −.0000650 |

The minus-to-plus ratio is **16.48360767**. These are finite deterministic sign calculations against an analytic prediction. The errors shown exclude sampling, imperfect preparation, the realization of a local field operator and any calibration of the physical metric. With absolute errors e and u on δC and C₀ respectively, u<|C₀|, add at most (e+60|Y|u)/[60(|C₀|−u)] to the absolute slope error.

## One yes-or-no setting on three ensembles

Use a longitudinal derivative of **ψ** in the diamond's flat frame. Removing the varying field gain first is essential. The derivatives of g and h are opposite. The constant part therefore drops out of this mode. In the [clock-mode normalization](current_ball.md#a-finite-word-c-can-count) choose frequency band [1/4,1], H=2π√x/sinh(πx), b=∫H²dx and brackets for H²-weighted averages. The longitudinal mode with amplitude H/√b has displacement powers per unit squared amplitude

    L = R⁴ λ² b ⟨√(1+x²)⟩² / 3,
    Q = L [d² + R² λ² (⟨x√(1+x²)⟩/⟨√(1+x²)⟩)²/4],

for f and for either quadratic respectively, with d the centre value of l. In modular coordinate s, T=R tanh(s/2), j=dT/ds. The identity Tj²=−R(j²)′/2 supplies the imaginary Fourier factor iRx/2, which explains the second square. A transverse derivative gives zero on all three profiles.

Ask whether that mode has zero quanta. Call the probabilities p₀,pᵢ,pᵢᵢ on blank, I and II. For a displaced thermal oscillator the zero probability is multiplied by exp(−p₀ times displacement power). Hence

    2 pᵢ/p₀ − (pᵢᵢ/p₀)² = exp(−2t p₀ L).

This cancels Q at finite t. Using t=4096 for the detector forecast gives blank .901808. The test integrates the displaced thermal probability independently. Compare the negative logarithm divided by p₀ at the two velocities. A common efficiency and displacement scale cancel from the ratio. Separate losses need calibration. The smallest blank-to-II difference is only 7.8×10⁻⁷. Compare statistical intervals against admissible true rates. For two admissible triples with p₀≥.89 and logarithm argument ≥.55, error ε on each rate costs less than 15ε on the recovered negative log divided by p₀. Along their segment the normalized rates are convex mixtures and the logarithm argument stays between .55 and 2 by concavity. Differentiation bounds the sum of absolute sensitivities by (1+log 2+5/.55)/.89². This is a mode forecast in the field limit. One binary entropy does not equal the regional entropy.

## Challenge the beam identification first

An explicit rival multiplies all three profiles by 1+e y l for transverse coordinate y. Each is still a solution locally. Its diagonal contrast is still zero. Both tips **and the whole longitudinal mode** on y=0 are unchanged. Yet the flat stress is multiplied by (1+e y l)². Integrating on the rest ball changes Y by a factor

    1 + e²(d²R²/7 + λ²R⁴/63).

For e=100 the largest change exceeds 1.31%. Place an additional tip pair at y=±R/4, from central rest time 0 to R/2. The relative contrasts differ by 2e(R/4)(2d+λR/2) between sides. Even the smallest difference is .05904. The prepared sign reconstruction at N=2048 gives equal contrasts within 10⁻¹² in absolute K at both sides and at y=0. The smallest predicted difference in absolute K is above 7.68×10⁻⁶. With exact geometry, errors below 1.92×10⁻⁶ per calibrated reading separate the two predictions. This tests the specified drive and distinguishes this rival if the actual field is read with sufficient precision. A finite set of transverse comparisons does not certify arbitrary profiles.

## 2b · What remains for gravity?

If the same region is physically identified, the geometric area coefficient η is known and generalized entropy is stationary at fixed proper volume with the stated edge convention, then **η δArea = −δC/(60 C₀)**. The sign and moving-frame ratio are predictions to check on an independent geometric reading. No linked change of area has been measured on this apparatus. A fixed gain and unaffected geometry are still compatible with the two matter records alone. The [optical test](../row_27/beam_optics.md) gives a second prediction under a common metric equation. This null source is radiation and supplies no stationary mass.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.null_beam` from the repository root.
