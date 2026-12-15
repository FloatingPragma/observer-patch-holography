# From two signed launches to the collective pulse

**The same paired sign comparison measures a conserved sweep quadrature and the three moments of the compact pulse.** For the field limit prepare one weak superposition on **each** independent pair of paths, with one common hidden sign. A single superposition of the blank and one excitation anywhere fails even at first order.

[Sign experiment](signed_marks.py) · [Calculated responses](signed_marks.json) · [Guide return](../row_28/guide_current.md) · [Field construction](../row_28/current_field.md) · [Moment inversion](SixMarks.lean)

## 2a · What the taps determine

Take the two E,D paths, each initially blank Ω, and J=X(E)⊗X(D) of the guide comparison. F advances both paths one AB sweep, two continuing writes per holder. Remove the blank phase. At n sweeps call the joint sign operator J(n)=F⁻ⁿ J Fⁿ. Take N sweeps per unit of m, mₙ=1/8+n/N. Use paths long enough for all lags, with the four taps starting at 2H+2 on 4H+8 holders for horizon H. These are prepared comparisons. The aligned origin, clock unit, coherent launch and phase axes are supplied.

Let g be the real compact primitive of the [odd pulse h](compact_current.md), translated to its launch centre. Write gₙ=g(mₙ), zero outside support. Define

    B=√π Σ gₙ J(n),      b=‖BΩ‖²,       hₙ=N(gₙ₊₁−gₙ₋₁)/2.
    L(σ,ξ)=√c (Ω−iσ√ξ BΩ),              c=1/(1+ξ b).

The shape specifies launch amplitudes, including the backwards evolutions of the individual tap profiles. It does not require a backwards clock. The charge stays fixed. Supply a common fair sign σ to two independent pairs and hide it. On each pair choose one of two E taps and one of four D taps uniformly. Multiply the two X signs by the sign of the D weight. This binary answer has mean ⟨J(n)⟩/√8. Counting colour 2 on separate launches gives the blank probability c.

Every odd blank moment of J vanishes by colour-2 parity on the first path. With Wₖ=⟨J(k)J(0)⟩ the only positive-lag imaginary part is Im W₁=−1/2. Consequently the conditional mean of the binary answer is σ√(πξ/2)c hₙ/N. For agreement probability pₙ,

    hₙ² = 2N²(2pₙ−1)/(πξ c²),     ξ>0.

All trials count. Independent signs give pₙ=1/2. The [record](signed_marks.json) uses ξ=1. This calibrates any smaller strength by the stated preparation rule. The probability difference shrinks with ξ/N². No achieved counting precision is assumed.

## A second reading of the same energy

Let Q(g)=−N Im⟨BΩ,F BΩ⟩. The blank gives zero and the launched mean of the Hermitian price N(F†−F)/(2i) is ξ c Q(g). This operator commutes with every whole sweep. A phase comparison with a bypass would measure it given that extra control. Independently the blank guide tapes predict it by weighting Wₙ₋ₖ₊₁ with πgₙgₖ, since FJ(k)Ω=J(k−1)Ω. Only the two unit lags contribute to its imaginary part. Thus

    Q(g)=πN/4 Σ (gₙ₊₂−gₙ)² = M_N,
    (M_N,E_N,P_N) = π/N Σ (1,mₙ,mₙ²) hₙ².

The sign of the ordered contact matters. Conjugating the turns preserves the squared signal but reverses Q. The [ordered Y calibration](../row_28/guide_current.md) resolves that convention. For real polarization Q(g,k)=[Q(g+k)−Q(g−k)]/4 the other moments obey

    E_N=Q(g,m g),              P_N=Q(m g)+M_N/N².

Indeed the centred difference of m g is mₙhₙ+(gₙ₊₁+gₙ₋₁)/2. Summing the cross terms telescopes. These are predictions for extra launch shapes. Only M_N uses the original launch alone in the sweep comparison.

The [independent checks](test_mark_limit.py) use lag +1 to predict all three moments from the ordered tap calibrations for both widths on five meshes, and with the centre shifted by ±1/32. They compare the predictions with the two-pair probabilities. A direct replay on two 28-holder paths checks the phase sign and normalization at ξ=1/4.

**Colour count control.** The number of marks on a pair is zero or two. Its mean derivative at ξ=0 is 2b, read as 2(1/c−1) at ξ=1. For widths 1/80 at N=5120 and 1/160 at N=10240 the sampled primitive is identical up to translation. The two count slopes are both .29128647 but M_N is 28.37594 and 56.75187. At increasing common N the count slopes again approach the same value by scale invariance of the current kernel. The energy ratio tends to two.

## A response action and its calibration

As in the [single-path action](pair_ruler.md#1--the-action-and-its-scope), keep the measured first step. Here xⱼ is the joint amplitude on the two paths at sweep j and F acts on both. Consider the quadratic action with fixed temporal endpoints

    𝓘 = (N/2) Σⱼ [‖xⱼ₊₁−xⱼ‖² − ‖(I−F)xⱼ‖²].

Varying both quadratures gives xⱼ₊₁+xⱼ₋₁=(F+F†)xⱼ. The v4 branch x₁=F x₀ gives exactly xⱼ=Fʲx₀. Under xⱼ↦exp(−iεⱼ)xⱼ the coefficient of εⱼ₊₁−εⱼ is **−N Im⟨xⱼ,xⱼ₊₁⟩**, the conserved phase current above. A different first step F† also solves this recurrence and reverses the current. The prefactor uses the chosen mesh duration 1/N. This constructs a response action on joint amplitudes. It gives neither a unique microscopic action nor a measurement of work during switching.

**Frequency scope.** The finite sine price need not be positive on arbitrary launches. On these smooth preparations one can also check the limiting branch. For this argument lengthen the paths with H/N→∞. On BΩ use the unnormalized spectral measure of Nθ, F=e⁻ⁱᶿ with −π<θ≤π. The guide limit for the overlap with its translate by ⌊Ns⌋ sweeps gives for each fixed s

    ∫₀^∞ ω |ĝ(ω)|² exp(−iωs) dω,       ĝ(ω)=∫ g(m) exp(iωm) dm.

Indeed the second sampled test is g shifted by ⌊Ns⌋/N. The second spectral moment is uniformly bounded by (π/2)²‖N(F−I)BΩ‖², bounded in turn by the same guide estimate on the forward difference N(gₙ₊₁−gₙ). This also removes rounding of s by Cauchy–Schwarz. Hence the measures converge weakly by their Fourier transforms and their first absolute moments converge by the second-moment bound. For the signed principal lift, |θ−sin θ|≤θ²/2 gives

    |⟨Nθ⟩ − Q(g)| ≤ π² ‖N(F−I)BΩ‖²/(8N).

Thus Nθ, N|θ| and N sin θ all have limiting mean ∫₀^∞ ω²|ĝ|² dω=π∫ h²=M on BΩ. This equals the [scalar action's integrated stress](compact_current.md#2a--one-preparation-two-readouts) at release, since w=0 and ∂ₘw=h(r)/r give 2π∫₀^∞ h(r)² dr in coordinates relative to the pulse centre. Here N|θ| is a spectral diagnostic. Negative phases prevent its general use as a generator of F. Other whole-turn lifts, a common stock price and the physical time unit remain undetermined.

## The actual collective launch

Let the angular menu have independent pairs with weights wⱼ>0 summing to one and converging as a quadrature to uniform solid angle. Take

    ⊗ⱼ Lⱼ(σ,t wⱼ),           t≥0,         N² w* → 0,       w*=max wⱼ.

For K equal weights one sufficient choice is K=N⁴. In each bracket the sampled coefficients are −iσ√(πt/K)gₙ. Use **one** sign for the entire product. With b as above and cⱼ=(1+t wⱼ b)⁻¹ the summed conserved price has expectation t M_N Σ wⱼ cⱼ. Its slope at zero is exactly M_N. The relative loss at finite t is bounded by t b w*.

Here b stays bounded. For example the real zero sum of W and |Re Wₖ|≤1/k² for k>0 give

    b = −π Σₖ₌₁^∞ Re Wₖ Σₙ (gₙ₊ₖ−gₙ)²
      ≤ π(∫ h² + 4 Σₙ gₙ²/N).

Use k²∫h²/N for the inner sum up to k=N, and 4Σgₙ² thereafter. The infinite-path replacement is exact for the needed two-point lags before applying the zero sum.

**Bounded measurements.** Compare each bracket with exp(−iσ√ξ B)Ω. By the scalar second-order remainder and the normalization cost their vector distance is at most ξ(‖B²Ω‖+b)/2. Their overlap is real by parity. Thus the squared product distance is at most the sum of the squared distances, by telescoping the product of real overlaps of modulus at most one. For any effect the absolute probability error is at most

    t √w* (‖B‖√b+b)/2 = O(t N √w*),

since ‖J‖≤√8 and Σ|gₙ|=O(N). This compares two finite preparations even after forgetting the sign. By the [Weyl product limit](current_ball.md#preparation-and-measurements), ordered exponentials on fixed smooth tests therefore give the displaced field. The normalization is B=2π times the smeared directional scalar. Its signed shift on the central clock is ±√t h, and on translated tests it is the angular average of ±√t h(m−ν·r).

**Ordered polynomial tests.** For clarity, bounded-effect convergence alone does not justify these. In each term group the insertions by their common pair index. For a smeared factor A=√π Σ fₙJ(n)/(2π) the vector AΩ is bounded and ‖A‖=O(N), uniformly for the smooth directional tests. A singleton has mean 2σ√ξ c Im⟨A B⟩₀, giving σ√ξ c Σ fₙhₙ/N. Two factors have their ordered blank mean up to O(ξN²) by parity. A block of size k≥3 has absolute mean bounded by

    Cₖ Nᵏ⁻² (1+√ξ N)²,

by leaving the outside factors on the blank in each term of the expansion. Including the k angular weights √wⱼ and summing that block costs O((N√w*)ᵏ⁻²) for bounded t. Singleton and pair sums have bounded total absolute weight, and allowing repeated indices between them costs O(w*). Thus only the displaced Wick moments survive, averaged over σ last. Independent signs per direction remove the displacement in this limit.

**Failure of one global linear superposition.** Put B₀=Σ√wⱼ Bⱼ. A single normalized (1−iσ√t B₀)Ω changes the second moment of B₀ at zero by ⟨B₀⁴⟩₀−⟨B₀²⟩₀²→2(lim b)²>0. The corresponding Weyl displacement commutes with B₀ and changes it by zero.

## The central square and the regional comparison

There is a direct bound even before smooth time smearing. At a common stop take the canonical central scalar Ψₙ=Σ√wⱼ N Jⱼ(n)/(2√π). For the signed product,

    |(⟨Ψₙ²⟩ₜ−⟨Ψₙ²⟩₀)/t − hₙ²|
       ≤ w* [(1+2tb) hₙ² + 4b N²/π].

The cross terms give hₙ² Σᵢ≠ⱼ wᵢwⱼ cᵢcⱼ. The change of each same-pair J² is at most 2ξ b‖J‖² by parity and normalization. This proves the bound, including the right derivative at zero. For k=0,1,2 integrate with πmᵏ on the mark range. The additional quadrature error of the sign estimate relative to π∫mᵏ h² is bounded by

    π/N² [‖h‖∞ ‖h″‖∞/3 + ‖(mᵏ h²)″‖∞/12]

by the centred difference and trapezoid rule, for a pulse inside the marks with one mesh step of clearance.

**2b · What this transfers.** In the limiting [scalar algebra](../row_28/current_field.md), the [untagged regional theorem](current_ball.md#two-independent-routes-to-the-derivative) and [radial clock identity](compact_current.md#2a--one-preparation-two-readouts) give the vacuum-subtracted entropy slope on any enclosing aperture (a,b′),

    Y(a,b′)/(2π) = π∫ [(m−a)(b′−m)/(b′−a)] h² dm
                 = [(a+b′)E−P−ab′M]/(b′−a).

Here E is the moment in the central dilation clock convention. The [two-sided thermal path](pulse_curve.md) has this same tangent on the effective regional algebra. It is a separate preparation. The product above supplies only the positive side. Taking the guide limit on fixed tests first gives no convergence theorem for entropies of arbitrary growing finite guide registers. Thermal oscillator counts before clipping require local quadrature access beyond the two sign trials. No proper clock, dynamical area, fixed-volume admission or Newton coefficient is inferred from the launch.
