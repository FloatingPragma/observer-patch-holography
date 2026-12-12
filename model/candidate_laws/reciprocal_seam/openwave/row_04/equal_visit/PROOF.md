# An all-contact preparation bound

[Experiment](README.md) · [Columns](acquire.py) · [Independent count](check.py) · [Finite identities](Visit.lean)

## Two histories on one physical seam

Use the [registered charged repair and exchange](../../../electric.py), c1 on the blank and both private coins, and [c2 through c5](../../../SPEC.md#declared-construction). In either orientation the strict column has two terms with zero shift and two with shift J = ±3 on the contact. The two locations have opposite signs. The exchange interchanges them within each coin and applies the difference in shift. Both stocks are single. Write the two alternatives in a basis absorbing the strict minus sign. The exchange then has a common minus. The adjoint of the c1 echo swaps blank with the symmetric combination, leaving the difference unchanged. The selected stay outcome removes the shift even on the history whose last word was moved. [Direct five-word check](test_visit.py) retains both private coins.

Use [the displacement identity](../capture/PROOF.md) in this dressed basis. Let k be an eigenvalue of the positive area-normalized face operator, with normalized seam column U as in the [oscillator proof](../quantum_flight/PROOF.md). Thus UᵀU = k on that line. Use h = 1/3, κ = 18, ω = √(k(1−k/36)) and R = 1−k/18−iω/3. These expressions are per mode. The one-step impulse after removal of the write is

    d = (R−1)(ω−ik/6) UᵀJ /(k√(36ω)) = −i R UᵀJ /(3√(36ω)).

The first path has an impulse then one free rotation. The second starts from the vacuum, rotates it, then has the impulse. The scalar price on each path is the same, −(9+2Jᵀe)/108 for any common stationary gradient e, since the field before its sole active interval is vacuum in the translated coordinates. No field-dependent phase choice is needed. The two radiation amplitudes after removal are a = Rd and b = d. Reversing J negates both. Any final reading that retains the link shift is outside the selected stay branch.

Put s = ‖a‖² = ‖b‖² and L = a†b = s − x + iy. Let Z = exp(s) − Re exp(L). The unnormalized radiation from the selected outcome has density operator equal to 1/8 times the outer product of the coherent vector difference |a⟩ − |b⟩. The two private coins factor out. The stay flag has probability exp(−s)Z/4. Move has the same probability. Blank takes the rest. Vacuum cancels exactly. The probability weights after the flag are

    wₙ = (sⁿ − Re Lⁿ)/n!,     P(n) = wₙ/Z,     w₁ = x = ‖a−b‖²/2.

In particular the only one-quantum direction is f = (a−b)/√(2x). A bridge has UᵀJ = 0 on every line, hence no flag. Every nonbridge has positive circulation at the two incident faces. At least one d is nonzero and the corresponding R differs from one, so x > 0 and Z > 0. No minimum preparation probability independent of size is claimed.

## What remains after the source stops

Calibrate the receiver from separate sharp copies. In real modal coordinates start at q = 0, momentum −UᵀJ/3 and drift to q = −UᵀJ/9. This is b in symmetric complex coordinates. One further kick and drift in registered order gives a. Time evolution on continuing comparisons multiplies each line by R, including at the receiver predicting f. The [occupation proof](../quantum_flight/PROOF.md) gives unitary transport with no creation part. Thus the complete one-packet probability, both splitter statistics and the probability of no outside photon stay invariant at **all** available counts. The real-step test advances both histories through 1,024 records on every mode. The detector sees the field after release. All charges then see the quiet operation.

For a balanced splitter with auxiliary vacuum, the probability of just one specified side clicking is Σ wₙ/2ⁿ divided by Z. Let B denote the probability both click. Two or more quanta give both clicks with probability at least one half. A separate sorter counts any quantum outside f, an event O. The coherent amplitudes along f are A = (x+iy)/√(2x) and B₀ = (−x+iy)/√(2x). Thus

    P(no outside) = Σ |Aⁿ−B₀ⁿ|²/(2 n! Z),
    P(exactly one in f and none outside) ≥ 1 − 2 P(B) − P(O).

Here the total vacuum is zero. With background vacuum leakage one must also subtract the measured no-click probability. Detector efficiency and a lossless passive sorter are calibrations. Splitter and sorter probabilities are model predictions on independent copies. In this calculation each absolute probability error ε in the two events costs at most 3ε on the lower bound.

## Why the detector works regardless of contact selection

This bound assumes the registered chart class, including simple trivalent wiring before abstentions, areas at least 5/6, k ≤ 9 by [the area bound](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean), and the declared values of h and κ. For the launch edge j put pᵢ = Uⱼᵢ²/kᵢ. Use the ordinary Euclidean norm on seam readings.

* The sum p of these weights is the diagonal of the orthogonal projection onto face circulations. These lie in the kernel of divergence. The squared norm of the gradient part of a unit impulse is the least squared flow carrying one unit between its endpoints. If the direct edge carries z, at most two other edges at each end share 1−z. The two sets are disjoint. Hence the cost is at least z²+(1−z)² ≥ 1/2, giving p ≤ 1/2.
* The first moment ℓ = Σ pᵢ kᵢ is the sum of inverse areas of the two incident faces, at most 12/5. Each contribution to s is sᵢ = pᵢ√kᵢ/(36√(1−kᵢ/36)). Then x = Σ sᵢ kᵢ/18 lies in (0,s/2]. Cauchy gives

    s ≤ √(pℓ)/(36√(3/4)) < 0.03514,
    b₁ = 2s − x = Σ pᵢ√(kᵢ(1−kᵢ/36))/18
       ≤ √(ℓ(p−ℓ/36))/18 ≤ √1.04/18 < 0.05666.

For the final inequality first increase p to 1/2. The resulting radicand increases throughout 0 ≤ ℓ ≤ 12/5.

By Cauchy on a,b we have y² ≤ 2sx−x². Thus Z ≤ exp(s−x)(exp(x)−1+sx−x²/2) ≤ x exp(2s−x). To see the last inequality, bound the series from cubic order in x by x times the exponential tail starting at second order in s, since x ≤ s. Hence the true one-count fraction is at least exp(−b₁) > 0.94491.

A less sharp algebraic bound is useful as a check. From 1−exp(−x)cos y ≤ x+y²/2 obtain x/Z ≥ exp(−2s+x/2). The multiplier of pᵢ√kᵢ/36 in 2s−x/2 is √(1−kᵢ/36) plus its reciprocal, at most 7/√12. Therefore 2s−x/2 ≤ (7/√12)√(6/5)/36 < 0.0615. [Lean](Visit.lean) checks the resistance, phase, numerical square and cubic Taylor inequalities and the detector union bound. The estimates for exponentials and the remaining attachment are given here.

For the actual splitter and sorter lower bound, both errors vanish at n = 1. At n = 2, 2w₂ = xb₁ + y². Exactly y² of the unnormalized weight is in the selected direction because |A²−B₀²|²/4 = y². Thus 2P(B)+P(O) gets precisely xb₁/Z from that sector, including overlap of the two errors. For n ≥ 3, wₙ ≤ n²sⁿ⁻¹x/n!. Indeed, telescope the tensor difference between n copies of a and n copies of b. Each of its n terms has norm s^((n−1)/2)√(2x). The coefficient of w₃ in the failure estimate is at most 2.5 and every higher coefficient is at most 3. The fourth term in this upper bound is 2s³x and all subsequent ratios are at most 5s/16. Using Z ≥ x(1+b₁/2) gives

    2P(B) + P(O) ≤ [b₁ + 3.75s² + 2s³/(1−5s/16)] / (1+b₁/2)
                 < 0.05969.

The last expression increases in both variables over these intervals. Thus even the conservative detector bound exceeds **94.031%** on every nonbridge. This argument uses no selected spectrum or return layout. It makes no guarantee of distinguishability from a stopped packet on arbitrary geometries.

## Checks and limitations

The stopped comparison through n counts has one-packet probability (x/Z)|Σ sᵢ kᵢ Rᵢⁿ/(18x)|². At one count this also checks a single missed step. The marked control removes the cross term in the source density. The omitted-exchange arm has one stationary and one twice-driven branch. Their relative phase is −(18+12eⱼ−ℓ)/108 in double-first orientation, from summing the two sharp prices. Reverse eⱼ on relabelling. The companion orientation can have a different background. The omitted exchange can still pass in some cases and thus cannot alone identify the proposed source.

The second calculation solves the generalized face eigenproblem and sums the number series through n = 12, with absolute omitted unnormalized mass below 10⁻²⁷ from 2Σ sⁿ/n!. The smallest measured flag exceeds 0.00013, making that truncation negligible on the four charts. Floating point comparisons use absolute tolerance 6 × 10⁻¹². The layout-independent analytic bound does not rely on numerical diagonalization.
