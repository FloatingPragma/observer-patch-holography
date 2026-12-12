# Inferring the whole opening

## Two ways to compare the addresses

Use the [incidence proof](../confined_birth/README.md#why-every-unmeasured-exterior-change-vanishes) and [calibrated quadrature](../terminal_line/README.md#what-is-subtracted). On the common link j let J = ±3 be its possible sharp write, d the confined pattern, N = 2 or 6 its area norm, X = dⱼJ and w the projection of the other writes. For the stay and move alternatives use Z = 0,1. With ν = √203/6 define

    R = (11−i√203)/18,  q = (ν−7i/6)/√7,
    (a,b) = (X,w)/√(36 · 7Nν),   p = dⱼ²/(7N),
    G = ZJ − dⱼ(w+ZX)/(7N),      σ² = 63p/ν.

The voltage centre at count l is G + 2σ Re[q Rˡ(b+Za)]. This uses a zero common steady reference. A separately measured steady voltage can be included, with the corresponding phase calibration. Alternatively sum the simultaneous d-weighted readings as in the earlier receiver to remove the steady term. A varying unknown reference would spoil the reading. The projection confines the difference to this line, even for a degenerate frequency. The collar is identical in both alternatives at fixed coin. Primary repairs on the singles are quiet. The only launch is the ordinary strict service.

First include the link translation in the address. A full swap undoes J on move and applies J on stay. The residual line in these coordinates has coherent centres u = Rⁿb and v = Rⁿb + (Rⁿ−1)a. The ordinary prediction T is the normalized difference of |0,u⟩ and exp(iφ)|1,v⟩. The [displacement law](../capture/PROOF.md#calculating-the-comparison-twice) gives

    z = exp(iφ) ⟨u|v⟩ = V exp(iθ),    V = exp(−a² |Rⁿ−1|²/2),
    θ = −n[1/12 − ν a(a+2b)/3] + a(a+2b) Im(Rⁿ).

The bracket is the stationary gradient contribution with the cross term from the other writes. In particular θ at one comparison is always −1/12. Independent tests accumulate the phase one step at a time. Second, include only the stationary translation in the address. The full transverse line then has centres Rⁿb and Rⁿ(b+a), overlap magnitude exp(−a²/2), with a displacement in the swap. These two assignments are related by an address-controlled unitary. The observed records are identical.

## Certifying a voltage centre without an occupation cutoff

At the nominated appointment let P project onto the span of the two indicated address and line vectors, with identity on any unobserved factors. Write e for the missing probability. Evaluate the voltage bank separately on each address. Subtracting the predicted centre after each extra delay implements one common displacement at the appointment followed by calibrated rotation. In this frame the target on each branch is the blank. With f(x) = exp(−x²/2), blank variance one and A the weighted average of the eleven rotated f operators, the following bounds hold for the blank projector B.

    BAB = B/√2,   (I−B)A(I−B) ≤ .36(I−B),   ‖(I−B)AB‖ ≤ .00029.

Here are the changes needed to the [full higher-input proof](../terminal_line/PROOF.md). Integrate the generating function for normalized Hermite polynomials against f and the standard normal. It gives exp[−(s−t)²/4]/√2. Matrix entries vanish at odd n+m and at 2l = n+m equal

    (−1)^(m+l) (2l)! / (4^l l! √(2 n! m!)).

For n < 40 and m ≥ 192 the ratio in magnitude to the next nonzero entry two columns later is (n+m+1)/(2√((m+1)(m+2))) < .61, taking later over earlier. Twice the sum of squares in columns 192 and 193 bounds the tail in these rows by 10⁻¹⁹. Now ∫ f² dx = √π. Thus the squared Hilbert–Schmidt norm of the product on axes separated by α is 1/(4|sin α|). Subtract the squared norm captured between the first forty numbers, bounded below using the same integer rounding and tail estimate. The square roots of the remainders are stored as cross. For a unit vector above 39 the mean s obeys s² ≤ (max wⱼ)s + 2 Σᵢ<ⱼ wᵢwⱼ cross[j−i] since f² ≤ f. Its positive root is below .14244.

On 1 through 39 apply the earlier block bound with denominator .36 minus this certified high bound. The row sum is below .35479. The separate column from the blank has norm below .00029. [Integer enclosures](vacuum.py) use units of 10⁻¹⁴ and the [exact powers and square roots](../terminal_line/bound.py). The infinite complement is included. Numerical integration in the tests checks the low entries independently.

Consequently a lower bound S on score gives, for any 0 < h < .347107,

    S ≤ .707107 (1−e) + .36e + 2 · .00029 √e,
    e ≤ (.707107 − S + .00029²/h)/(.707107 − .36 − h).

The smallest bound from the listed h is valid on the same event. Invalid addresses earn zero. This inference assumes faithful branch and voltage calibration, no address changes during the extra waits, and the known action of those waits on arbitrary inputs. It does not assume free action before the appointment.

## Two bounds using the signs

Let M combine the two odd-minus-even observables with weights cos θ and sin θ. Use the predicted direction. In the exchange convention its off-diagonal blocks are unit phases with the odd sign. Use zero on invalid labels. Thus PMP = V(2|T⟩⟨T|−P), with identity on spectators, and the block from P to its complement has norm √(1−V²) by squaring M. For t a lower bound on its mean, the overlap probability F with T satisfies

    t ≤ V(2F−1+e) + e + 2√((1−V²)e).

Solving gives the fourth stored bound. On every separable mixture F ≤ (1+V)/2 by the larger eigenvalue of the reduced two-address target. This first comparison is sufficient in 295 cases.

**A sharper comparison uses the same readings directly.** Fix either assignment and let D = √(1−|⟨u|v⟩|²) be the trace distance between its branch line targets. Consider a product of the line with everything else, with address probabilities p₀,p₁. The probability inside P is bounded by the larger eigenvalue of the sum of the two line projectors weighted by p₀,p₁. The trace is at most one, the product of its two eigenvalues is p₀p₁D². Thus e ≥ p₀p₁D², also when the vectors coincide. Any calibrated exchange between these addresses has mean of magnitude at most 2√(p₀p₁) by Cauchy, including the displacement option. Averaging over products and using convexity of the square gives

    4e ≥ D² t²      for every separable input and positive sign lower bound t.

Include all spectators coupled to the address on that side of the comparison. To infer a result for the reduced pair alone requires the stated exchange to act trivially elsewhere. The smallest observed violation D²t²−4e exceeds .007115 after launch in the first convention and .016716 at all appointments in the second.

**Two appointments.** For the all-zero other writes b = 0, allow any fixed unitaries U₀,U₁ changing the line coordinates separately at each address. The stay target is constant. The distance between the two moved targets at successive counts remains √(1−exp(−7a²/9)) under U₁. If both appointments were separable, the triangle inequality through the common stay target bounds this distance by the sum of 2√e/t at the two appointments. Even using only the unturned sign, the observed distance exceeds that sum by more than .01425 on all 156 adjacent pairs. This excludes a single such assignment explaining both as products or mixtures of products. It does not pick which appointment for an unknown assignment. With exact ordinary scores e = 0 and the aligned signs never vanish, so the same conclusion follows for any two successive counts on continuing copies. One appointment can always be made separable for this pure prediction by mapping one line centre onto the other. Two is minimal for that question.

In the exchange convention an additional exact bound follows from rotation. With α = acos(11/18), 6α < 2π < 7α. In any seven successive counts the largest circular gap is α. At least one phase lies within α/2 of π. There V ≤ exp(−1.89 · 3/(56ν)) < .959. This supplies a separated comparison at arbitrarily late appointments under the proved free step.

## What an exact sign at formation can establish

Use the full transverse line, with annihilation operator B here. Consider arbitrary branch changes after the writes that preserve the two measured occupation means b² and (b+a)², with the calibrated stationary translation already removed. An exact odd sign at release on the valid sector forces equal weights and the two purified branch vectors to agree after full exchange. In physical line coordinates the moved vector is D(a) times the stay vector up to the specified sign, with D the displacement. For the stay expectation,

    (b+a)² = b² + a² + 2a Re⟨B⟩.

Since a ≠ 0 this forces Re⟨B⟩ = b and hence ‖(B−b)ψ_stay‖² = 0. The number recursion uniquely gives the coherent vector times an arbitrary common spectator. The argument holds for every b including a wave from other writes. The two means must be established or imposed in the alternative class. [Lean](Whole.lean) checks the scalar elimination and the two earlier inference steps. The operator premises and detector bounds are separate.

For b = 0 restrict further to fixed number-preserving isometries on the outgoing line, |k⟩ ↦ |k⟩|e_k⟩ on move, with |f⟩ the stay environment for the blank. Require a common initial memory and the same maps for the other probes. With π the Poisson probabilities of mean a² the probability of the wrong sign is exactly

    r = ¼ Σ π_k ‖e_k − f‖².

All weights are positive. An exact zero forces agreement at every k. A finite upper limit on r gives Re⟨f|e_k⟩ ≥ 1−2r/π₂ for k ≤ 2, since π₂ is the smallest of these three weights. For any moved input through two including an external reference, orthogonality of k makes its overlap amplitude with the unchanged output and f a weighted mean. The overlap probability is at least (1−2r/π₂)², over **99.89%** on all 26 contacts. This is conditional on that fixed channel and ideal address and sign calibration. Hidden memory depending on preparation, different actions in other lines, loss, false passes or number-changing dynamics require a separate test. No quantitative claim for arbitrary high inputs follows.

A minus sign at k ≥ 2 on move gives r = 1−(1+μ)exp(−μ) for μ = (a+b)², including nonzero b. This control preserves every branch number probability. It changes the exchange sign. An early orthogonal location record gives zero complex sign. A frozen pulse at age three instead changes the voltage mean in blank units by 2 Re[q R^(5j)(1−R³)(b+Za)] at extra delay 5j. A shift x changes the expected point fraction from 1/√2 to exp(−x²/4)/√2.

## Counts and errors

The receipt keeps the raw successes in order voltage, real sign and imaginary sign. Its five bounds in units of 10⁻¹⁰ are the score floor, missing probability ceiling, aligned sign floor, joint probability floor and first separable ceiling. The signal model generates independent binomial banks using analytic probabilities. The sharp writes and phase settings are supplied. Each bank has L = 2²⁷ attempts. Across 1,394 banks use two-sided Hoeffding radius √(log(2 · 1394/.005)/(2L)) for fractions. Add .00001 for the score, double that total radius for signed means. Project the two signs with the absolute coefficients for error. The calibration budget is an assumption on induced means, including centre placement, gain, waits and readout. A drifting exchange operator outside this budget invalidates the inference. The remaining .005 covers 41 ideal zero-failure upper limits r ≤ 1−(.005/41)^(1/L), below 6.72 · 10⁻⁸. These special limits require trustworthy failure detection without the larger systematic allowance.

For a prospective sensitivity check, charge the ordinary ideal predictions twice the stated radii for sampling and inference. With V > .94 the joint probability floor still exceeds .98 at 2²⁷ trials and .96 at 2²⁴. The 1,394-bank guarantee covers the finite family only. Exact longer-time predictions use the evolution proof.
