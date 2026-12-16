# When do whole detector histories agree with one field?

**2a · On the independent guide refinement, every fixed finite adaptive experiment with the bounded field probes below has the same limiting record law as the free scalar.** This includes correlations after an earlier question disturbed the source. The conclusion is conditional on implementing those probes. For binary kicks, the [controlled neutral guide](guide_control.md) supplies an implementation with additional seats and appointments. The [sharp return experiment](screen_return.md) measures a two-point input on finite paths. Those four presence rates alone do not give a general field instrument.

[A numerical two-decision test](field_sequence.md) · [The alternative with one mark per path](paired_moment.md) · [What a fixed prefix can decide](return_memory.md)

## The comparison

Use the blank, ordered clock, gain and real smooth compact tests F of the [field construction](../row_28/current_field.md). Write Aₙ(F) for its smeared field at refinement n and A(F) for the corresponding Gaussian field. Each path uses two continuing writes per sweep, N sweeps per delay unit, with the ends beyond all tested lags. Keep the same calibration across experiments. Independent directions approximate the uniform sphere and N² max wⱼ tends to zero. The construction gives convergence of **all ordered moments** on the blank to Wick moments of this one field.

A detector team C records a choice, a reply and its local appointment. D can select a later setting from the shared replies. Specify the causal order, all allowed choices, gains and clock correspondences in advance, and retain refusals and misses. Each intervention has finitely many outcome operators (Kraus operators), complete when all outcomes are included. Allow fixed finite sums and products of

    Wₙ(F) = exp(i Aₙ(F))

with fixed complex coefficients and finite auxiliary registers. Use the same instructions for W(F) on the field. For example a controlled kick and a binary analyser give K±=(I ± exp(iθ) Wₙ(F))/2. The two squared norms sum to one. A question on a fresh copy in place of continuing the first copy defines a different experiment.

## From moments to a disturbed record

First take any fixed ordered product of kicks. Replace its factors from right to left by Taylor polynomials. With the already replaced tail Pₙ fixed, the vector error at the next replacement is bounded by

    ‖(exp(iAₙ) − Tₖ₋₁(iAₙ)) Pₙ Ωₙ‖ ≤ ‖Aₙᵏ Pₙ Ωₙ‖ / k!.

This follows from the scalar integral remainder and the spectral theorem. Factors still to the left are unitary. For each fixed k the squared numerator converges by ordered moments. In the limit Wick pairing bounds the numerator by C Bᵏ √((2k+2d−1)!!), with d the degree of P. Indeed each of the finitely many test covariances is bounded and there are at most that many pairings before taking the square root. The bound divided by k! tends to zero. Choose each degree after fixing the tail, then take n large for the finitely many moments used. The same estimate holds on the field. Thus every ordered kick expectation converges, without a uniform bound on ‖Aₙ‖.

At a leaf multiply the actual outcome operators in chronological order, latest on the left, to obtain Bₙ. Its probability is the expectation of Bₙ†Bₙ, a finite linear combination of ordered kick expectations. This keeps the intermediate disturbances. Sum over unresolved labels. A deterministic policy selects one fixed sequence of actions on each leaf because the apparatus cannot depend on future choices. Average over independent private tapes for randomized policies. See [branch_complete and eventWeight_eq_pairing](../../../../../Lean/EventAlgebra/NativePublicEventGrammar.lean) for the finite instrument algebra. These steps prove convergence of the joint law and every conditional prediction on histories of positive limiting probability.

**Sharp field bins also transfer** for a fixed real smear of nonzero limiting variance, including finite intervals and half-lines. For a finite sum Pₙ of kick products, consider the spectral measure of Aₙ on Pₙ Ωₙ. Its characteristic function converges at every real frequency by the kick result, including convergence of its mass. This gives weak convergence (equivalently test smooth compact functions by Fourier inversion, then use convergence of total mass). The limiting measure has no atoms. Each kick product on the blank displaces the Gaussian by a real shift by the free field's scalar commutator, and a singleton projection killing each vector kills their sum.

Approximate the next bin indicator in this limiting measure's L² by a finite trigonometric polynomial. Discard small tails, smooth the bin edges and periodically extend across a larger interval, then take uniformly bounded Fejér averages. The squared approximation error converges for that same polynomial at finite n since it is bounded and discontinuous only at null endpoints. Thus a bin projection on the already approximated tail can itself be replaced in vector norm by a sum of kicks. Its norm at most one propagates the previous tail error. Induction from the right gives the same history result for these projections. This step requires a **calibrated spectral detector of the collective smear** with the projected update on each bin. A local presence question on a tap has a different effect.

## A finite error test

For depth L of the binary analyser above let δ bound the error of each ordered kick expectation of length at most 2L used on any branch. At each leaf the absolute coefficients of the expansion of B†B sum to at most one before combining like terms. Thus the leaf probability error is at most δ and every event differs by at most

    min(1, 2ᴸ δ / 2).

This uses normalization on the full tree. For other fixed instruments multiply the leaf errors by the respective coefficient sums. [joint_record_error](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/NativeOverlapPopulation.lean) checks linear error propagation and [event_contrast](../../../../../Lean/Geometry/ReciprocalSeamBoundaryFlux.lean) bounds any randomized decision by the total variation of the complete records. Alternatively if every common reachable next-reply law differs by at most ε in total variation, coupling replies up to the first mismatch gives at most 1−(1−ε)ᴸ for the transcript. These are bounds on unconditional events. Conditioning on rare words can magnify errors.

For the independent guide construction δ has a direct bound. In each word of length ℓ let Aⱼᵢ be the centred directional summands before multiplication by √wⱼ, with the field normalization absorbed. Use uniform bounds ‖Aⱼᵢ Ωⱼ‖ ≤ a, ‖Aⱼᵢ‖ ≤ bN as in the [guide estimates](../row_28/current_field.md). Put

    qⱼ = −½ Σᵢ ⟨Aⱼᵢ²⟩ − Σ_{i<k} ⟨Aⱼᵢ Aⱼₖ⟩,
    Q = ℓ²a²/2,    t = N √(max wⱼ).

Let q be the analogous ordered quadratic expression on the target field, whose Gaussian kick expectation is exp(q). A valid per-word error bound is

    |Σⱼ wⱼ qⱼ − q| + (a² b ℓ³/6) t exp(bℓt) + (Q²/2) max wⱼ.

Indeed each directional expectation starts at 1+wⱼqⱼ. At total degree k≥3 each moment is bounded by a²(bN)ᵏ⁻² using the two outside vectors, with coefficient sum (ℓ√wⱼ)ᵏ/k!. Replacing the quadratic truncation by exp(wⱼqⱼ) costs at most wⱼ²Q²/2 since Re qⱼ≤0 and |qⱼ|≤Q. Both products have factors of modulus at most one, so replacement errors add. This quantifies the [independent-direction argument](../row_26/current_ball.md#preparation-and-measurements). The first term still requires the measured or proved covariance accuracy, including angular and clock errors.

Take the maximum over a fixed finite panel. Every term tends to zero, so for any prescribed accuracy one refinement threshold works for the entire panel. This is agreement on each fixed finite experiment. For growing depth the displayed bound needs 2ᴸδ to vanish, or a different estimate such as Lε tending to zero. A single Level 202 run supplies no such refinement. The separate [finite reply certificate](../rest_reference/ReplySpan.lean) uses a predictive dimension bound that need not survive a growing guide. Neither result derives access to collective kicks, a physical angular chart or a common spacetime from the local rates alone.
