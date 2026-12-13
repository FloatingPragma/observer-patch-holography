# Which scale do the two visitors resolve?

The [two visitors](README.md) at 100–103 and 726–1049 can predict a half point from charge comparisons that use no visitor prices. There is a second explanation for every normalized reading. A clock with the measured transition frequency suffices. The records do not distinguish the spatial extent of a charged core from the period of the driven transition.

## From the three alternatives to one line

Use the label order in [the preparation](acquire.py). The blank and stay alternatives have the same charge on the small side. Move differs by m = ±3. Write P for the indicator of move. The electric reader sees F + mP. A bridge has no circulating component, so no unknown transverse term enters this total. The supplied echo J interchanges the blank and the signed combination of stay and move. Its remaining eigenvalue is +1 or −1 in the two echo settings. In either case an eigenspace has dimension two and intersects the two-dimensional kernel of P. A vector in the intersection remains an eigenvector after multiplication by the diagonal electric phase, which is scalar on that kernel. This direction is invisible to P. Its orthogonal complement contains move and has dimension two.

Denote the eigenphase separation per cycle on the latter plane by ω, c = cos ω and the two weights of move on those eigenvectors by λ and 1−λ. Starting in move, the probability of a different position at count n is

    pₙ = 1 − |λ + (1−λ) exp(i nω)|² = D(1−cos(nω)),   D = 2λ(1−λ).

The three-age preparation weights t, 1−2t, t with t = 1/(2−2c) cancel the oscillatory term on this plane. This proves stationarity for the electric readings used here. The RMS displacement from the mean in either individual bright eigenvector is R = √(D/2) in units of the endpoint separation. The one-cycle displacement is v = √p₁, so v² = 2R²(1−c). This is the [finite clock identity](Clock.lean). It does not assert that the selected stationary mixture has that same width.

## From the measured prices to the half point

Write q for the reader's transfer and w for the writer's charge in thirds. The immediate mixed price difference is q w/9 by expanding the two squares. Returning the writer leaves a phase on move relative to the other two alternatives with angle proportional to 2mw/108, including the calibrated change of action in the control. Conjugation by such a phase changes a density matrix by a linear combination of cos φ − 1 and sin φ. Dividing by the immediate difference and comparing w = 1 and −3 separates the two terms in [the reader](read.py). The two angles differ and the two response columns are independent for the calibrated settings.

The odd term is proportional to the commutator of P with the electrically stationary preparation on the bright plane. This has zero diagonal in the cycle eigenbasis. At delay zero it contributes zero to P. The remaining two off-diagonal terms therefore give a sine with the same ω. With the separately calibrated first coefficient h₁ the delayed coefficients satisfy h₀ = 0 and hₙ₊₁ = 2c hₙ − hₙ₋₁. Summing with weights exp(−sn) for s positive gives h₁/(2 cosh s − 2c). Normalize by its limit as s decreases to zero. The fraction of the **induced correction** retained and the corresponding half point are

    f(s) = (1−c)/(cosh s−c),     s½ = acosh(2−c) = 2 asinh(v/(2R)).

The direct term stays present. The two-contact sign, absolute amplitude and the change on switching off the echo are additional observations. The normalized formula alone does not predict them.

## A comparison that removes the radius input

Use only the position change probabilities at one and two cycles. Then c = p₂/(2p₁)−1. This predicts the same half point and normalized curve without the broad-window estimate of R. The [independent test](test_onset.py) checks 36 preparations and controls against [the reported comparisons](comparison.json). Across 252 held fractions the largest absolute difference is below 10⁻⁸. The half points agree within 10⁻⁹ per cycle. These tolerances apply to calculated expectations. The broad-window clock uses a binomial average over 32 steps. Its fractional residual is at most ((1+c)/2)¹⁶ < 2.4 × 10⁻¹⁰ because c < −.50. The visitor sum ends at 96 cycles. The replay compares these finite readings directly.

At 100–103 with twelve records per cycle the base mixture assigns probability p to move. Its measured position spread √(p(1−p)) is .441462 for a vacancy and .471208 for a negative single. The line widths are .446017 and .499584. Substituting the preparation spread would change the prediction. The charged line has a well-defined scale on this preparation, but the present data cannot identify it with the spatial scale of a released charge. The two readings of width must stay separate.

A discriminating comparison needs a probe with independently calibrated spatial resolution on the same excitation. Hold the measured clock line fixed while changing the spatial profile, or derive the connection between that profile and the two-visitor response from the observer records. Repeating the same temporal weighting at more rise times cannot distinguish these explanations.
