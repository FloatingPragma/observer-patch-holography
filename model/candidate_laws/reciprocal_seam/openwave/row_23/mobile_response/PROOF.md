# Where the scale comes from

[Observer experiment and controls](README.md) · [Rational checks](bound.py) · [Rising input checks](read_ramps.py)

## Which ground preparation is selected?

Let n = 10w + r with 0 ≤ r < 10 be the signed number of steps including windings on the loaded rim. Every turn deposits three electric thirds per edge, and each of the r additional hops deposits three more on its own edge. A colour circuit subtracts one third from each. In the recorded energy units the change from the unloaded electric reference is

    V(n,j) = (10w² + 2wr + r)/2 − jn/3 + 5j²/9.

The [existing stationary release](../../row_02/stationary_recoil_lines/README.md) has one dressed hop −1/2 to each adjacent word. A common material offset cancels. Denote this real Jacobi matrix by Hⱼ after subtracting the last scalar. The [full calculation](circuits.py) instead sums individual electric works and retains the scalar. The leading growth of V is quadratic in n. A bounded hopping term preserves compactness of the resolvent. The bottom is attained and has a strictly positive eigenvector. Taking absolute values lowers the hopping form unless neighbours have common phase, and a nonnegative eigenvector vanishing at a site vanishes at its neighbours by the recurrence. Two independent ground vectors would give a linear combination vanishing at a site. This proves uniqueness in this fixed one-stock, fixed winding-sector preparation. The filter has positive overlap with the sharp home.

The ordinary primary guard on a single and vacancy is quiet. Neither the existence of this conditional minimum nor the presence of the rank-49 birth forces the loaded sector or the exchange dwell. In particular the same balanced source can keep the lower off the rim. Its empty target then has only the direct work. A rule selecting this mobile ground preparation as a vacuum of the whole law has not been established.

## An intrinsic scale within this sector

For either detector in the [work table](README.md), W/D = j−n/scale with **scale = 10/3**, that is W/D = j−3n/10. An incident turn of sign σ replaces the target generator by Hⱼ−σn/3 up to a scalar. During a short dwell ℓ the derivative at zero, in the interaction picture, is iσn/3. This is a derivative in duration of a whole integer turn. For the two arms take opposite σ. The input difference in the mean of n to first order, divided by two, equals

    (2σℓ/3) Σₐ mₐ sin(Δₐu),
    mₐ = |⟨a|n|g⟩|²,    Δₐ = Eₐ−E_g > 0,

where u is time remaining after the insertion and g the selected ground line. This follows by multiplying the amplitude to reach a by the unperturbed ground amplitude, adding the conjugate and summing over all terminal words. The ground diagonal contributes zero. The duration derivative is justified on the confining ground vector, which lies in the domain of n². The derivative of the final first moment also follows by graph-norm differentiation. Iterating the eigenvalue equation gives polynomially weighted square summability of every order, since finite shifts preserve each weighted space. For bounded times the diagonal evolution preserves these norms and the hopping is bounded in each such space. This permits differentiation of the finite composition at zero duration on that vector.

For pulses of width εd times the corresponding component of f(u), normalized by ε and the direct price, the finite-grid first derivative including the terminal comparison is

    C = 1 − (d/5) Σᵤ f(u) Σₐ mₐ sin(Δₐu).

Thus a known duration alone does not give the line. The fixed diagonal would give zero commutator on every preparation if exchange were parked. The [two-colour and tag measurements](ramps.json) use precisely the same kernel since both prices measure the same reduced work.

For f(u)=exp(−zu), first take the weak limit on each finite grid, then d to zero at fixed duration, then duration to infinity at Re z > 0. Summability of m follows from finite ground variance of n. It permits the sum, integral and limits by domination, giving

    C(z) = 1 − Σₐ mₐ Δₐ / [5(Δₐ² + z²)].

The isolated positive gap gives the static limit along real z down to zero. A nonzero first m gives a genuine pole at ±iΔ₁. All higher terms are regular nearby by the gap to the second line. The undamped finite sinusoidal measurement is a separate finite-window experiment. For real positive inverse time s, 1−C(s) decreases strictly from the static reduction to zero. Let ρ be the ratio of higher-line to first-line static reduction. Then the retained fraction is between F and (F+ρ)/(1+ρ) where F=1/[1+(s/Δ₁)²]. Every other line retains at least as large a fraction and at most one. Hence for any upper bound r on ρ below one, the unique half point obeys

    Δ₁ ≤ s_half ≤ Δ₁ sqrt((1+r)/(1−r)).

This onset follows from the charged mobility spectrum. The contraction of the pulse train toward its end has been included. Neither a static charge form factor nor a changing analysis bandwidth is fitted to the effect.

## Certification from the isolated operator

The first two energy brackets are independently recorded in [the bias comparison](../../row_12/flux_period/readings.json) and the unbiased gap also in [the original charge comparison](../../row_02/stationary_recoil_lines/readings.json). Their clock measurements put the first line in 0.66263–0.71899 and 0.35871–0.43493 respectively. The chronological order here is unbiased then biased. Exactly one drive in each grid lies in the appropriate interval. The stronger numerical predictions use the following independently checkable operator bounds.

1. Restrict to |n| ≤ 24 for upper eigenvalue bounds. For lower bounds delete each crossing hop and subtract 1/2 from both of its ends. The difference is positive by the square of the difference across the bond. The exterior cannot contribute any of the first three lines by V ≥ n²/20−|n|/3 and the absolute row sum. Rational Sturm sign counts on both restrictions give the first three enclosures in [bound.py](bound.py). This bounds the infinite problem.
2. Round each proposed ground and first excited vector and eigenvalue to multiples of 10⁻¹¹. Check squared norm within 10⁻⁹ of one and norm of the residual below 10⁻⁸ including both exterior hops. The other spectrum lies more than 1/4 away. The spectral projection bound on the perpendicular norm is therefore 4 × 10⁻⁸. After choice of sign and accounting for normalization each vector error is below 10⁻⁷. Since Hⱼ ≥ n²/40−10/9−1 and E_g < 0, the norm of n g is below 10. For the finite excited trial vector v, the norm of n v is below 25. The error on the transition amplitude is below 4 × 10⁻⁶ by moving n onto these two vectors in the respective error terms.
3. Expand half the expectation of [n,[Hⱼ,n]]. The spectral sum Σ Δₐ mₐ equals half the sum of g(n)g(n+1) over all n. Indeed the double commutator replaces each off-diagonal −1/2 by +1/2 and has no diagonal term. The norm of the half commutator is at most 1/2, so the same error allowance suffices. Subtract the lower bound on Δ₁ m₁ and divide by the second gap lower bound to bound all remaining m.

| Bias | Δ₁ | m₁ | Δ₂ above | Σ higher m below | Static reduction |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | .689622–.689625 | .575–.576 | 1.036486 | .003346 | .1667572–.1676936 |
| 1 | .397403–.397408 | .897–.898 | .710700 | .104868 | .4514252–.4814453 |

The higher static weight divided by the first is at most Δ₁ times the higher m bound divided by Δ₂ m₁. The [exact square comparisons](read_ramps.py) give the two half points in the main text. The static intervals round outwards. The position and winding detector measures n directly. It could also recover the individual transition weights from isolated position distributions with the ground and first excited sign patterns, or from an independent weak impulse. Here the sharp quantitative enclosures use the measured circuit grammar and its supplied generator.

For the sinusoidal experiment the magnitude of d times the midpoint exponential sum at detuning x is d |sin(Tx/2)/sin(dx/2)|, T the observation length. Split the first sine into two exponentials. Bound the near sum from below by T[1−(Tx/2)²/6] and off-resonant sums from above by d/(v−v³/6) with v=d|x|/2 below one. Use the full gap bracket with the appropriate endpoint and charge all higher lines against the prediction by T Σ higher m /5. This includes any aliases. For 64 actions with unit spacing the first winner's induced magnitude exceeds 3.479 and all other drives give less than 0.554. In the biased bank it exceeds 4.160 against less than 2.559. The [same inequalities](comparison.json) hold with their respective bounds at the other tested schedules.

## Numerical qualifications

The rigorous intervals above apply to the infinite ladder's weak response. The finite pulse trials are numerical comparisons without a laboratory shot bound. The [acquisitions](drive.py) and [ramps](ramp.py) keep all levels of the finite matrices through |n| = 32 and 48 and compare odd work within 5 × 10⁻¹¹. A separate diagonalization to 40 predicts the weak response from the isolated field prices. The two sinusoidal widths give worst complex errors .0029293 and .0007324. At the smaller width one division on each work mean contributes at most 1.8 × 10⁻⁸ per normalized colour component before any other errors. Dimer probabilities use 10⁻²⁰ divisions. The measured duty errors are below 3 × 10⁻⁶ and the rates recovered near the bright end or from the two quadratures differ from command by less than 10⁻⁷. The two replay cutoffs and finite timing tests are convergence checks. They give no strict continuum bound on finite-pulse nonlinear errors. Rounding a basis price or altering the direct intervention can vitiate the comparison, which is why both receivers and both pulse signs are checked.
