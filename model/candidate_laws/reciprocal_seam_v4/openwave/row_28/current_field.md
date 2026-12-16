# From colour returns to a free scalar field in three spatial dimensions

**The ordered returns determine a free scalar theory on a prepared family.** A separate ensemble of v4 paths supplies each direction. With the specified normalization the limit fixes the two-point function, all higher moments and a quadratic field action. Selecting those directions, clocks and couplings in the same physical experiment remains open.

[Current and contacts](guide_current.md) · [A single path per direction](wedge_current.md) · [Finite detector](surface_readout.md) · [Scalar metric](affine_patch.md) · [Clock controls](guide_spectrum.md)

## 2a · From terminal signs to a family of comparison settings

The holders on the [two paths](guide_current.md) measure the real and imaginary parts of Wₙ, the ordered return of a bounded, centred local comparison J. One sweep costs two continuing records on each path. The [one-path alternative](wedge_current.md) has the same limit after dividing its four-site J by √2. The paths can be lengthened to keep the observation cone away from both ends.

Independently, the [three reporting homes](local_gain.md) recover X=(m,r) with |r|<m<1. Use this answer to set the comparison delay hₓ(ν)=m−r·ν of a unit direction ν. A separate monitor supplies a positive smooth gain A(X). These are instructions for probes. Identifying X with a localized event in a common spacetime takes an additional measurement. The gains used in moments below are calibrated means. A fresh independent trigger for each factor gives the product of those means. Sharing a trigger can change it.

Supply independent copies labelled by directions νⱼ with positive weights wⱼ summing to one. Require their weighted sums to converge to the uniform angular integral dΩ/(4π). Fix N sweeps per unit of delay. No synchronized clock outside these experiments is needed. The angular sampling, correspondence between directions, comparison origins and conversion to sweeps are part of this construction.

## 2b · What follows from the turns?

Use a smooth real test density F of compact support inside the preparation domain. Its directional probe is a smooth function of the delay s,

    fν(s) = ∫ d⁴X F(X) A(X) δ(s−hₓ(ν)).

Equivalently substitute m=s+r·ν and integrate over r. The supports and every needed derivative are bounded uniformly on the sphere. On path j let Jⱼ(n) be the local comparison evolved by n sweeps. Use

    J_N(f) = √π Σₙ f(n/N) J(n),
    Φ_N(F) = (1/2π) Σⱼ √wⱼ J_N,ⱼ(fνⱼ).

The sums describe ordered moments on the invariant blank. Products of measurements taken successively on one disturbed launch would require their own instrument. The two-point function here is accessible from fresh terminal signs. The higher moments are a mathematical implication of the specified unitary and preparation.

**One channel.** In the covariance, group the double sum by lag k. The multiplier of πN Wₖ is

    N⁻¹ Σₙ f((n+k)/N) g(n/N) = ∫ f(s+k/N) g(s) ds + O(N⁻ᵖ)

for any fixed p, by the trapezoidal formula with smooth compact support. The bound is uniform in the shift and direction. Since Σ|Wₖ| is finite, taking p>1 makes the summed error vanish. The [current limit](guide_current.md) applies to the resulting smooth lag test, uniformly by the same second-difference and tail bounds. This gives kernel −(s−s′−i0)⁻². Endpoint vectors J_N(f)Ω have bounded norm. The operator norm itself is at most a constant times N.

**Many independent directions.** Take a sequence with N² maxⱼ wⱼ tending to zero. One can also take the angular limit first at each N. In any ordered moment group factors by their common direction index. A singleton vanishes. An r-factor block with r≥2 is bounded by a constant times Nʳ⁻² by placing the first and last factors on the blank and using operator norms only between them. Its weight sum is bounded by

    Nʳ⁻² Σⱼ wⱼ^(r/2) ≤ (N √maxⱼ wⱼ)ʳ⁻².

Hence all blocks larger than pairs disappear. In a pairing the weight lost to repeated labels is O(maxⱼ wⱼ). Products of two-point functions survive with their order inside each pair. This proves Wick's rule, including zero odd moments, for the constructed limit. It is a sufficient scaling, with no claim of minimality. A finite mesh of 32 angular bins does not establish joint Gaussian statistics.

A [finite control](test_guide_current.py) shows why the independence matters. At a single count the fourth moments of X(E) and X(D) on the blank are 2 and 5/2. Their product J has variance 1 and fourth moment 5. Independent directions with coefficients √wⱼ give a fourth moment 3+2Σwⱼ² before temporal scaling. Reusing one physical mode in every direction need not remove that excess.

## The resulting field and its action

The [angular locality test](../consensus/angular_locality.md) checks whether a second weighting can describe a jointly local field. The [additional mode control](../consensus/sector_copy.md) separates a new resolution channel from a changed source. The [two gravity coefficients](../consensus/shear_action.md) need independent light records.

With increasing m as the frequency convention, the limit of the two-point functions is

    ⟨Φ(X)Φ(Y)⟩ = A(X)A(Y)/(4π²) ∫ dΩ/(4π) ∫₀^∞ ω exp[−iω(Δm−ν·Δr)−εω] dω
                → A(X)A(Y) / {4π² [|Δr|²−(Δm−i0)²]}.

The ε limit is distributional. Angular averaging gives sin(ω|Δr|)/(ω|Δr|), with value 1 at zero. Integration gives the displayed denominator. Thus ψ=Φ/A has the [canonical massless vacuum correlation](https://arxiv.org/pdf/1706.05834#page=3). Its wave operator vanishes against every insertion by the null plane waves and Wick's rule. Equivalently the wave-equation test has zero norm on the field domain generated by these moments. The sign of the ordered imaginary part follows from the phase convention. Reversing the clock orientation, for example choosing −log m, reverses that sign.

Adopt the [common interval convention](affine_patch.md) in signature (−+++), with g=L²η/A² and φ=Aψ/L. The product rule gives

    A³ □η(φ/A) = L² (□g φ − Scal(g) φ/6).

A canonically normalized local quadratic action with this equation is

    I = −½ ∫ d⁴X √|det g| [gⁱʲ ∂ᵢφ ∂ⱼφ + Scal(g) φ²/6].

The 1/6 follows from that change of field and metric. Boundary terms and terms depending only on the metric are undetermined by the field equation. The turn and the specified readout now supply the free scalar input of the earlier calculation. The common physical interval standard, scale L and identification of this readout with what freely placed observers detect are still hypotheses.

A [second test of the coefficient](../consensus/local_source.md) starts from [the lowest two count bits](../consensus/count_flag.md) of each effective mode on the paired guides. Requiring the flat stress derived by metric variation of this action to agree with the bulk response fixes the curvature coefficient to 1/6 within the one-parameter improvement family, on preparations that distinguish it. This agreement does not determine the metric-only action or the Newton coupling.

With A=m the reconstructed metric is a de Sitter patch of curvature 1/L². Along r=0 the ordered comparison for Φ, multiplied by 4π², is −1/[4 sinh²((Δ log m−i0)/2)]. A constant gain gives a flat metric with the same directional delays. The [finite clock test](guide_spectrum.md) distinguishes the detector assignments. It cannot decide which is proper time.

## What this gives the gravity question

A sphere of directions and a record coordinate suffice to assemble these 3+1 dimensional field correlations. Independent guides are a supplied surface preparation. There is no proof here of a local interacting 2+1 dimensional boundary theory, an AdS dual, an autonomous v4 vacuum or a metric action. In particular the same field calculation on a fixed metric permits different energy fluxes. A gravity inference still needs the response of **that same** geometry to the measured stress, including a calibrated area change at fixed proper volume. The [gravity plan](../GRAVITY_PLAN.md) tracks this separate test.
