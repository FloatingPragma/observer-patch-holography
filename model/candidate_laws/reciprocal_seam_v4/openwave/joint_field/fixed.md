# One continuing contact with an exact energy balance

**A sharp release predicts a persistent beat at 87.** The field can change the transfer probability and share energy with the pair. A single correlation corrects the previously observed mismatch on a fixed contact. This changes the experimental [joint calculation](ACTION.md) and leaves [registered v4](../../SPEC.md) unchanged. The reference, operating schedule and transverse preparation are supplied. None of this calculation assigns a gravitational mass.

[Plan](fixed_plan.md) · [Calculation](fixed.py) · [Results](fixed.json) · [Independent oscillator and kick tests](test_fixed.py) · [Face measurements](fixed_region.md)

## Records and action

Use the [complete Level 3 experiment](SPHERE.md) with release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Holders 84 and 87 count repeated comparisons of seam 123 from release. The lower has charge −3, the upper zero. Stocks at 116, 344, 119 compensate. Use the recorded strict reading r = 0 on 84→87 with the lower at 84 as a **fixed reference** throughout. This choice must be justified separately on a changing set of contacts. The archive supplies the chart and reference. Fresh simulated trials supply the field, stocks and continuing comparisons.

P asks if the lower is at 87. S exchanges the two stocks with the full write J = 3. In the translated coordinates E = y + J eₐ P with eₐ the active unit link, S just flips the word, x = yₐ. The [field conventions](neighbour.md) are h = 1/3, κ = 18, χ = h/(2κ), g = π/4, B = h C A⁻¹ᐟ² for curl C and face areas A, p = A⁻¹ᐟ² Φ for raw flux. The commutator of y and p is iB/(2χ).

Take the part D of the tip question which is constant under the reference contact Hᵣ. If Π labels its distinct spectral projectors, put

    Hᵣ = g(I−S) + χJ(2r+J)P,     D = Σ Π P Π.
    H₁ = χ‖y‖² + Hᵣ + 2χJ(x−r)D,      H₂ = χ‖p‖².
    U = exp(−iH₂) exp(−iH₁).

This replaces P by D only in the coupling away from the reference. Averaging P under the continuous reference generator gives D by integrating each frequency difference. Orthogonal projection removes just the off-block entries, giving the closest commuting matrix in squared matrix norm. No observer selects a branch. On each of the two unit parameter intervals use L = i(ψ†ψ̇−ψ̇†ψ)/2 − ψ†Hᵢψ. The interval parameter orders the factors of one count. It introduces no additional physical clock.

On a bridge x is fixed by the exterior for this two-word sector. Choosing r = x gives the registered electric and exchange operation. Reversing the two ends sends (x,r) to (−x−J,−r−J). For equal charges or g = 0 the original respective factors follow, taking D = P when g = 0. These checks do not derive the choice of reference in new sectors or establish all gauge requirements on cycles.

## Where the balance went

Put Z = y + J eₐ D, T = Hᵣ − 2χJrD − χJ²D². Then H₁ = χ‖Z‖² + T. Both D and T are conserved. T is the commuting projection of g(I−S) plus χJ²D(I−D), hence positive semidefinite. The update is

    p′ = p − BᵀZ,     Z′ = Z + Bp′,
    E′ = E + J eₐ(P′−P) + Bp′.

The divergence still follows the tip and the direct change of flux reaches only the incident faces. This is locality of one split step. The translated Z is an auxiliary combination of existing readings. It needs no stored work account.

With Q(X,p) = ‖X‖² + ‖p‖² − sym(XᵀBp), where sym takes the Hermitian part, expanding the two shears gives Q(Z′,p′) = Q(Z,p). The conserved reading is

    χQ(Z,p) + T = χQ(E,p) + g(I−S) + χJ(D−P)[2(x−r)−(Bp)ₐ].

The last term can have either sign and is unbounded on the oscillator domain. This is how the example avoids the [bounded correction obstruction](split_price.md). It requires changing the force as well as reading the correlation. For d = χJ(2r+J)/2 and ω² = g²+d²,

    D = [I + d {d(2P−I)−gS}/ω²]/2.

Thus the new comparison is a real linear combination of tip and exchange readings correlated with a single field quadrature. Use separate copies for incompatible settings. The quadrature commutes with the translated word questions. A supplied joint analyser is required.

## Pulses

Use the common minimum-norm gradient μ, μₐ = −.598089964609, zero mean raw flux and c5 fluctuations. Start the lower at 84. For sharp x the transfer probability is (g/ω)² sin²(ω + χJd(x−r)/ω). Average over the field. The signed [neighbour pulses](neighbour.md) on face 37 at tilt one give

| Pulse | Tip probability | Field change | Exchange change | Correlation in | Correlation out |
|---|---:|---:|---:|---:|---:|
| Negative | .498820398 | +.027049075 | −.041568367 | −.015028104 | −.000508812 |
| Positive | .498820398 | +.023971318 | −.041568367 | −.018105861 | −.000508812 |

The two pulses, blank and two unit drives of face 40 balance to within 10⁻¹⁴. The latter drives give .497352992 and .500287802. Choosing r = −J/2 removes feedback and gives .5 on all five. The tests compare an independent truncated oscillator calculation to Gaussian quadrature. The conservation identity itself has no truncation.

## Which frequency can be read?

Split eₐ into transverse and longitudinal parts eₜ and eₗ. Let dₛ be the tip probability on eigenvector s of Hᵣ, f = ‖eₜ‖² = .32168758. Prepare that vector times a translated c5 vacuum with mean y = μ − J dₛ eₜ. Then the mean Z is a gradient. The remaining vacuum rotates by the same phase on both branches. Subtract the common base. Both the invariant and the one-count phase on these preparations give

    Eₛ = χ dₛ [2Jμₐ + J²(1−f)] + h J²dₛ(1−dₛ)f/(2κ) + g(1−⟨S⟩ₛ).

The tip probabilities are .47351143 and .52648857. The transverse energies are both .02004905 in field units, while Eₛ is .01881819 or 1.58864299 radians per count. On equal coherent combinations with aligned tip amplitudes, a real or quarter-turn relative phase measures cosine or sine at Δ = E₊−E₋ with contrast .99854012. Common oscillator phases cancel in this comparison. A general conserved oscillator quadratic need not generate the discrete rotation.

Even the sharp launch at 84 with **no tailored displacement** gives a narrow line. Let αⱼ be the displacement of one J write in normal mode j, nⱼ = |αⱼ|², N = Σ nⱼ = .03968287, θⱼ the one-step rotation, δ = d₊−d₋ and A₀ = 2d₊d₋. Translating to the stationary centre, rotating and translating back gives coherent amplitudes dₛ(exp(−itθⱼ)−1)αⱼ and phases −tEₛ−dₛ² Σ nⱼ sin(tθⱼ). Their overlap gives

    P₈₇(t) = A₀ [1 − exp(−δ² Σ nⱼ(1−cos tθⱼ)) cos(tΔ + δ Σ nⱼ sin tθⱼ)].

The departure from A₀[1−cos(tΔ)] is at most A₀ N |δ|/√(1−δ²) < .00105 at every count, using the exact Δ. Indeed |exp z−1| ≤ |z| for Re z ≤ 0 and 1−c²+δ²(1−c)² ≤ 1/(1−δ²). The first four nonzero counts give .4988204, .9971385, .4995016 and .0000941. A separate ordered kick sum checks 101 stops. Count aliasing and a common price offset remain. The unitaries do not select either stationary preparation.

Turning off exchange suddenly removes .00110292 or 1.56969341 radians of mean price on the two stationary preparations. The correlation has zero mean there. The field energy can then leave the link. Accounting for the controller under switching, motion across contacts and identifying a rest reference remain open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.joint_field
.venv/bin/python -B -m "$p.fixed"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_fixed"
~~~
