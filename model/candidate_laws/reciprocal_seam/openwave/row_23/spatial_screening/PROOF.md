# From registered writes to a spatial half point

[Observers and results](README.md) · [Recorded prices and endpoint means](records.json) · [Comparison](comparison.json) · [Finite inequalities in Lean](Spatial.lean)

## The ten interventions

Use the [charged guide](../mobile_response/README.md). Positions n include complete turns. Write n = 10w + r with 0 ≤ r < 10. Define mᵢ = w + 1 for i < r and w otherwise, for i = 0,…,9 in the direction starting from 1557806850 towards 1557806145. With b stored colour turns the signed readings are 3mᵢ − b in electric thirds. This follows on both sides of zero by induction. Moving the lower forward adds three on exactly its departure link. The sum determines n once b is known. All observers can reconstruct the position histogram by comparing their signed records.

**Write a prefix Pⱼ.** The writer at 1557806904 exchanges along the path to site zero, along j links and out onto an enrolled empty holder. The displaced stocks retrace the access and rim links in the reverse swaps starting one step before that holder. Only the endpoints exchange. A second application restores them. Each intervening stock's contribution cancels edge by edge. The forward writer lowers every oriented price coordinate along its path by one. The full swaps have amplitude one. Thus no phase or report of n survives outside the guide. The full turn uses the original closed writer with the neutral retrace. These are commissioned reversible operations. The parked paths need no identification as free matter motion. [Wiring and checks on every word through ±32](measure.py)

Subtract the price at n = 0 before and separately during each write. By the sum of squares in eighteenths the free diagonal is ∑ mᵢ²/2 − bn/3. The change is −Pⱼ·m/3. The omitted constants, including all exterior costs, are independent of n and recorded. During exposure the same ten dressed exchanges give neighbours coefficient −1/2 on the winding ladder up to a scalar. An endpoint may still exchange when its neighbouring writer is parked outside. A terminal independent copy with a write probability ε therefore lowers the direct mean by εPⱼ. The [second colour](PROBE.md) reads the same comparison with a single unit shift on the chosen seam. Its constant quadratic cost cancels on subtraction.

## Which linear measurement is reconstructed?

In linear response put g for the normalized real ground vector, hₐ for an excited line, Δₐ for its gap and Mₐᵢ = ⟨hₐ,mᵢg⟩. In the interaction picture the first-order change in the ket under a brief pulse at time u before reading is i times its duration times the propagated vector (Pⱼ·m)g/3. Interference with the ground amplitude gives the sine of Δₐu. The factor three from the signed terminal word cancels the denominator. Subtract the mobile readout from the blank and divide by ε. The direct term and the motion together give

    C = I − 2 Mᵀ diag(f) M
    fₐ = d ∑ exp(−0.2u) sin(Δₐu)       on the ideal midpoint schedule
    fₐ = 1/Δₐ                          for static susceptibility.

The second formula follows separately by differentiating the normalized ground vector at zero applied field. The potential grows quadratically, the perturbations at most linearly and the ground line is isolated. Neither formula drives the acquisition. It propagates the entire finite ladder through each measured width and reads the unfiltered means.

Reversal of n reflects the links by R(i) = 9−i and negates m. The biases are exchanged. Both matrix elements in each product change sign, giving Cᵦ = R C₋ᵦ R. The complement of the first j links reflects to the first 10−j links. Thus

    Cᵦ Pⱼ = Cᵦ P₁₀ − R C₋ᵦ P₁₀₋ⱼ.

Use this for j = 3, 6, 8, 9 and take consecutive differences. [Lean](Spatial.lean) checks the two missing-prefix identities for a reflected row. The two unused but available routes check the consequence on actual pulses. The whole response is included by construction. Compare its uniform projection independently with the earlier two-sided work measurement. The linear combination gives a derivative from separate preparations. It need not describe a finite simultaneous fractional write. The finite calculation extrapolates linearly in width using 2C(ε/2) − C(ε). The comparisons of grids, cuts and widths are numerical stability checks. Only the static brackets below claim rigorous control on the infinite ladder.

## A prediction from the undriven preparation

For uᵢ = exp(iqi), q = 2πk/10, set X = u·m. It is n at zero and (exp(iqn)−1)/(exp(iq)−1) otherwise. Its increment per hop has modulus one in every bin. The matched reduction is

    Sₖ = 1 − Re(u* C u)/10 = (1/5) ∑ Wₐ/Δₐ,     Wₐ = |⟨hₐ,Xg⟩|²

in the static case. Completeness gives the zeroth moment T = ∑ Wₐ as the variance of X. For k ≠ 0 this is (1−|F|²)/(2−2 cos q) with F the characteristic function of the measured winding distribution. The weighted moment J = ∑ Δₐ Wₐ equals ⟨Xg,(H−E₀)Xg⟩. Substitute the ground equation into the diagonal and combine the two directions of each hop. This gives (1/2)∑ gₙgₙ₊₁ |X(n+1)−X(n)|², the same value for every k. These equalities also follow on finite cuts with the end hops omitted.

Remove the first line. Put t = T−W₁ and j = J−Δ₁W₁. The remaining inverse moment lies between t²/j and t/Δ₂. The lower bound sums the inequality w/δ ≥ 2aw − a²δw with a = t/j. The upper bound uses the second gap. [Lean](Spatial.lean) checks both finite sums. Take increasing finite spectral sets on the ladder. The sums converge by finite J, finite T and the positive first gap. Replace each moment by its outward interval, add back W₁/Δ₁ and divide by five. This bounds the effect before using any driven record. The first matrix element uses the proved eigenline, including the sign of its amplitude across sites. A detector of ground probabilities alone would miss this information.

**Arithmetic.** [The previous certificate](../mobile_response/bound.py) isolates all three necessary energies and bounds errors of each real trial vector by 10⁻⁷ in norm after a sign choice. The residual norm is below 10⁻⁸, including both leaked hops. For δ equal to the ground vector error, the spectral distance to the trial energy is below 2 × 10⁻⁸ by the residual. Thus ‖(H−Etrial)δ‖ < 4 × 10⁻⁸. Since H ≥ n²/40 − 19/9 by completing the square and bounding the hopping below by −1, and Etrial < 0, this implies ‖nδ‖ < 2 × 10⁻⁶. The trial second moment is below four, so the variance error is below 10⁻⁴ by the triangle inequality for the first and second moments.

For nonzero bins, F and the transition amplitude of exp(iqn) each have error below 2.1 × 10⁻⁷ by unitarity. Squaring and dividing by 2−2 cos q ≥ 0.38 leaves error below 0.000003. Orthogonality cancels the constant in X for the true transition. J has error below 0.000001 by the norm of the unit shift. The rational [arithmetic](moments.py) replaces √5 in twice the cosine by a bracket endpoint within 10⁻¹⁵. The absolute sums of the two trial weights are below 1.0001, so this changes each quotient by less than 10⁻¹². A common error of 0.00001 covers these steps. The uniform comparison uses the [independent static bounds](../mobile_response/read_ramps.py).

This establishes a bin coincidence for two preparations. The inequalities do not assert that an arbitrary density must screen on its inverse width, or that changing a guide leaves that width unchanged.
