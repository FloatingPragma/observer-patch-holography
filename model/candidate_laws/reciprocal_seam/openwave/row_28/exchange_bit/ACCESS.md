# Can either receiver do it alone?

This follow-up was chosen after seeing the complete Level 1 calculation. It asks if a receiver retaining one whole field could recover the same letter. It may measure that copy in any basis and know its age. It may have ideal vacuum calibration, but receives no other output. The proof uses only the first six opportunities for a dark sign on Level 202. It gives no lower bound on errors for different encodings.

**Claim.** On the stationary ground preparation, accepting every parked zero with probability at least 99% forces more than 1.04% error on one. Thus even one complete field falls short at the threshold where the joint reading works. We assume a centered ground on the transverse modes throughout a parked run, with identical static Gauss references on the copies. A common known displacement can be removed. All waits use the same idle dynamics.

## Norm from the first three local readings

Write C for oriented seam by face incidence and A for the positive diagonal of the face areas. On the seam space let X = C A⁻¹ Cᵀ. Its spectrum lies in [0,12] by the two-face difference bound. Resolve the outwards charge impulse p into eigencomponents pₓ. Define Jₖ = Σ ‖pₓ‖² xᵏ. The step response for the electric readings against p is J₀, J₀−J₁/9, J₀−3J₁/9+J₂/81. The [reciprocal readings](readings.json) give J₀=9, J₁=13.5 and J₂=94.5.

Each radiating mode has cos θ = 1−x/18, Ω = √(x(1−x/36)). In the [declared quantization](../../../SPEC.md#declared-construction) a single shift has squared coherent amplitude ‖pₓ‖²/(36Ω). The inverse shift one comparison later multiplies this by |1−exp(iθ)|² = x/9. The longitudinal sector returns to its original value. Thus the squared amplitude of an entire excursion is

    μ = Σ ‖pₓ‖² f(x)/324,        f(x)=√(x/(1−x/36)),  f(0)=0.

Cauchy and f(x) ≤ √(3x/2) give μ ≤ 1/24. In the probability weights x ‖pₓ‖²/J₁ on nonzero x the mean is J₂/J₁ = 7. The function 1/Ω is convex because Ω² is positive concave and the inverse square root is decreasing convex. Jensen gives μ ≥ J₁/(324 Ω(7)) > .0175.

## Count the first successes before any stopping could help

The sum and difference of the two copies, each divided by √2, are orthogonal bosonic modes for each frequency. This is a calculation of the two receivers' outcomes and requires no physical mixing at the source. A choice of which copy takes an excursion displaces the sum by α/√2 and the difference by ±α/√2, with ‖α‖²=μ. The sign of the exchange operator is the parity of the total difference occupation. The sum follows the same coherent path for either choice.

For bounding probabilities through six attempts, continue **even after success** in an auxiliary calculation and forget all the signs. The sum of the two sign channels is an equal mixture of the two possible displacements. At attempt j the unobserved difference is therefore a mixture of coherent amplitudes given by a sum of j rotated copies of α/√2 with independent fair signs. Write R for the squared norm in this mixture. Expanding the two powers and pairing equal indices gives

    E R = j μ/2,     E R² ≤ 3(j μ/2)².

Indeed each cross inner product in the square has absolute value at most μ/2. At fixed R the occupation distribution is Poisson of mean R. Odd probability (1−exp(−2R))/2 is at least R−R². Any odd result at j=6 requires at least one dark sign, since until a minus the difference retains even parity. The probability h of a first minus within six tries therefore obeys h ≥ 3μ−27μ².

Every first-minus branch agrees with the actual stopped process up to its first minus. At j that branch has only odd occupations in the difference. Its weight with three or more is at most the full unobserved factorial moment E R² divided by six, by positivity of all the other histories. Summing from j=1 to 6 bounds the total such weight by B = 91μ²/8.

## Where the single quantum goes

The squared norm of the sum displacement at the first minus at j is bounded by

    Σ ‖pₓ‖² f(x) (sin(jθ)/sin θ)² / 648 ≤ 3/11.

The ratio comes from the two appointments per attempt. Its square is at most min(j², 9/[x(1−x/36)]). For x ≤ 3 the geometric mean of these bounds multiplied by f is at most 3j/(1−x/36) ≤ 216/11. For 3 ≤ x ≤ 12, use 9/[√x(1−x/36)^(3/2)] ≤ 9/[√3 (2/3)^(3/2)] < 216/11. The common vacuum probability is at least exp(−3/11) > 3/4. Exactly one total quantum requires one in the difference and zero in the sum. Recombining the two modes gives that quantum to either copy with equal probability.

Consequently the joint probability p of a first minus by six, vacuum on the retained copy and exactly one quantum on the other, satisfies p ≥ (3/8)(h−B). The subsequent free waits preserve those projections. No term with more than one excitation can cancel this contribution.

## Every possible measurement on the one copy

Let E accept zero, and P denote the retained-copy vacuum projector, extended by the identity on the other copy. For a parked input the error condition gives ‖P(I−E)‖ ≤ .1 by (I−E)² ≤ I−E. Collect the unnormalized first-minus histories in an orthogonal direct sum ψ. Then ‖ψ‖²=h. The total error on a transmitted one bounds ‖Eψ‖² since E² ≤ E. If that error were at most .102², then

    √p ≤ ‖Pψ‖ ≤ ‖PEψ‖ + ‖P(I−E)ψ‖ ≤ .102 + .1√h.
    p ≤ .012444 + .061 h,   using 2√h ≤ .2 + 5h.

Combining both bounds gives .314 h ≤ .012444 + (3/8)B. Substitution of the lower bound for h contradicts it at both endpoints of the allowed μ interval and hence everywhere by concavity. The [Lean check](Exchange.lean) verifies this last separation. A single-copy recipient cannot reproduce the joint reading here. A rule that permits only independent local access needs a different code or a proof that the collective measurement can be synthesized on its interfaces.
