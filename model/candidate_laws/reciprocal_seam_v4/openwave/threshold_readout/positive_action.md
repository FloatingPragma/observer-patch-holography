# Can every term have positive kinetic weight?

**The measured response rules that out on these discrete clocks.** On the positive nine (P) the earliest contradiction comes at aligned lag 3 on even cuts. On the neutral nine (N) it comes at lag 5 on either array. This concerns the effective coordinates in a specified [quadratic action](cut_action.md). The underlying release still uses unitary visits.

[Integer comparisons](positive_action.json) · [Calculation](positive_action.py) · [Checks](test_positive_action.py) · [Single-cut reports](nine_scale.md)

Use the same supplied lowest lines of the held nine, companion on seat 9, and the same pulse and terminal flux readers as in [nine_scale.json](nine_scale.json). These are simulated comparisons on the [ten holders](nine_scale.md) on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. On fresh trials the source pair phases cut j by exp(iθFⱼ). The receiving pair reports Fᵢ. Use the recorded slope at zero, in billionths, with [aligned index](reciprocal_clock.md) difference cᵢ(s+n)−cⱼ(s)=2ℓ. One table Rℓ uses (0,2,4,6), the other (1,3,5,7). The analysis checks every repeated entry for agreement and uses reciprocity where only one direction was reached. The comparisons below are chosen after examining these reports.

## What a positive model must predict

Allow any fixed number of hidden coordinates. Require real, constant, symmetric nearest-time coefficients, positive definite kinetic matrix, no gyroscopic term and the same instantaneous coupling for the source and its adjoint readout. After normalizing the kinetic matrix the response to a drive f is

    x(t+1) = A x(t) − x(t−1) + B f(t)     A = Aᵀ
    y(t)   = Bᵀ x(t).

One step advances each appointment by four counts, or two units of the [cut index](reciprocal_clock.md#which-delays-agree). Start the response at rest. Set V₀ = B, V₁ = AB, V₂ = (A²−I)B and continue by the homogeneous recurrence. Then Rℓ = BᵀVℓ₋₁. In particular R₁ is positive semidefinite. Its measured positive diagonal excludes reversing the common response sign. Multiplying the V columns gives a Gram matrix

    G = [ R₁    R₂       R₃          ]
        [ R₂    R₁+R₃    R₂+R₄       ]
        [ R₃    R₂+R₄    R₁+R₃+R₅    ].

Every quadratic form of G must be nonnegative, even allowing unstable A.

* **Three lags.** Use u=(1,2,6,0), v=(0,−2,−4,0). On P even the reported uᵀR₁u + 2uᵀR₂v + vᵀ(R₁+R₃)v is **−0.613719421**. The positive model calls it ‖Bu+ABv‖². This uses five columns of the first eight. All 70 four-column principal blocks there are positive definite on the recorded integers. P odd gives +4.324886366.
* **Just two cuts.** On P even take b=(0,1,2,0). Form the five numbers bᵀRℓb by summing the single-cut reports. Their dot product with (9,−12,9,−4,1) is **−4.067664981**. It would equal ‖(A−I)²Bb‖². Moving both cuts one place over gives +2.720091286.
* **Neutral nine.** Take b=(1,2,3,1) on even cuts, reversed on odd. Weight the five numbers by (17,−24,21,−12,4). Both give **−22.637943774** for the proposed ‖A(2A−3I)Bb‖². Both P controls give positive answers.

At 10⁻⁶ absolute error on each of the 18 pulse means, the [Fourier inversion](nine_scale.md) costs at most 6√15 times that error. Indeed its sine columns have squared norm 19 and are orthogonal, giving squared weight norm 285/19. Allow 0.000025 per response including rounding. This also covers a direct slope uncertainty of 10⁻⁶. The three absolute coefficient sums are bounded by 261, 315 and 3822. The scores remain below −0.607, −4.059 and −22.542. These are tolerance requirements on the mean reports, with the launch, clock and pulse calibration held fixed.

## Why shorter records can agree

For P even use the first four columns of G. For N use eight. Write their principal block as G₀. Use the corresponding leading block H₀ of

    H = [ R₂      R₁+R₃   ]
        [ R₁+R₃   2R₂+R₄  ].

Both 2G₀±H₀ exceed 0.005 I by integer elimination. The error norm is bounded by 8 × 7 × 0.000025. Choose an invertible C with CᵀC = G₀, set A = C⁻ᵀH₀C⁻¹ and use the first four columns of C as B. Then −2I < A < 2I. With eight columns, AB equals the last four by the first block column of H₀. Substitution reproduces all responses through lag 2 for P even and lag 4 for N. This proves earliest failure among consecutive same-array records of this type. P odd passes the full five-lag Gram check. That check alone gives no long-delay conclusion.

The exclusion permits signed coordinates, differently coupled sources and readouts, additional temporal structure or another interpolation between reports. It gives no negative physical mass or independent determination of a continuum field action.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.positive_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_positive_action"
~~~

## How much negative sampled weight is necessary?

Use the same unscaled profile b for both pulse and readout. For a stable oscillator sum let x = 2 cos Ω and let μ be its signed weight in the first return. The scalar response at lag ℓ is the integral of pℓ(x) against μ, where p₁ = 1, p₂ = x and pℓ₊₁ = x pℓ − pℓ₋₁. Write M₊ and M₋ for the positive and absolute negative contributions. The measured first return fixes M₊−M₋.

The five-lag scores integrate (x−1)⁴ on P and x²(2x−3)² on N. On [−2,2] these lie between zero and 81 or 196 respectively. Thus a negative score of magnitude q requires M₋ ≥ q divided by that maximum. If the first return is at most h, the negative fraction is at least M₋/(h+2M₋). Carrying the same mean errors through both readings gives

| Profile | First return upper bound | M₋ exceeds | Negative fraction exceeds |
|---|---:|---:|---:|
| P even, two cuts | 4.20365 | 0.0501 | 1.16% |
| N either array, broad weights above | 40.25467 | 0.1150 | 0.28% |

In a positive continuous interpolation by independent undamped unit-mass oscillators with instantaneous reciprocal coupling, a mode of projected coupling g contributes g² sin Ω / Ω to that first return. Time here is in aligned sampling intervals. Every negative contribution requires Ω > π. There |sin Ω| ≤ min(Ω−π,1), so |sin Ω|/Ω ≤ 1/(π+1). Hence the sum of g² above π must exceed **0.207 on P even** and **0.476 on either N array** in this normalization. These bounds concern the oscillator interpolation. They identify no physical frequency in seconds.

The finite comparisons alone impose no fixed extra distance above π without a coupling budget. For L measured lags choose L distinct angles immediately below π. Their pℓ values form an invertible polynomial evaluation matrix. Solve for the L signed weights matching the reports. Any negative weight can use the reflected angle 2π−Ω and positive squared coupling instead. For symmetric matrix reports split each weight into its positive and negative spectral parts. As the angles crowd together the required couplings can grow without bound.
