# What H can keep from two consecutive answers

**Two ordinary names at H recover the earlier GH exchange probability.** Storing the complete quantum answers also preserves the source, but their joint entropy still misses the stationary derivative. Even an arbitrary final channel acting only on the continuing signal leaves a positive gap in the specified test.

[Calculation](held_answers.py) · [Receipt](held_answers.json) · [Exact bounds and checks](test_held_answers.py) · [Classical joint answers](joint_answers.md) · [One use](relay_entropy.md)

## 2a · A reading at H alone

Use the [same Level 202 release](action_flow.md), `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The stations D, G, H and I are 1549354381, 1549354373, 1549354375 and 1549354418. These are simulated follow-ups, with three equal-charge colours. Use the invariant GH lottery with p=1/6, 1/3 or 1/2 and independent uniform bystanders. Before the first DG set the local marks to 0 and count continuing records including waits. D sends independent uniform names at 0 and 5. The first active GH odd probability at mark 1 is s=(p+1/3)/2.

H records a name at 2, returns an independent colour σ and reads again at 7. Use the same basis for both names, drawn independently of D from the [four bases](relay_entropy.md). Keep all trials, pooling over both D labels. Let m be the fraction of identical H names. Then

    1−2m = 1/3 + (s−1/3)/8,      s = 17/3 − 16m.

The three values of m in order are 65/192, 64/192 and 63/192. Absolute errors below 1/384 distinguish them. Neither single H marginal changes with p.

To see this, imagine storing the first H colour untouched. The active GH pair has the invariant law Wₛ, with its two sector probabilities unchanged on GH. G's contact with uniform I halves the contrast from I₉/9. The next DG with a new uniform name halves it again. In memory,G order the pooled result is τ = I₉/9 + (Wₛ−I₉/9)/4. At the last GH the two H colours have law

    [τ + I₃/3 ⊗ σ + i[τ,I₃ ⊗ σ]]/2.

The commutator has zero trace against Swap and the equal-name projector in any common basis. The product term gives a fixed match of 1/3. The [common-basis identity](temporal_edge.md) therefore works even with one fixed basis on this invariant family. An immediate first read gives those same joint counts because σ is independent of its answer. A procedure that returns the measured colour has different correlations.

## A stronger detector

Now supply H a coherent local swap with an independent memory initialized to σ. At 2 store the complete first colour, leaving σ in the guide. At 7 read the two colours together. Choose independently among the four bases on each stored colour, with fresh copies per setting. For each pair of launch rays X,Y compare the nine-name frequencies on each of the sixteen settings. The two second-moment inverses reconstruct the joint density, using weights (P−I₃/4)⊗(Q−I₃/4) on the outcome frequencies for rays P,Q summed over settings. This is an instrument for the full spectrum. It requires phase preservation and calibrated bases.

Let S be the von Neumann entropy of these two answers conditional on X,Y, averaged over the 144 equally likely launch pairs. Take derivatives per s at 1/3. The [parity entropy](relay_entropy.md) h(s) is measured on separate copies.

| Return at H | Smallest blank eigenvalue | S′ | h′+S′ |
|---|---:|---:|---:|
| Uniform | .059028 | −.339236 | .353911 |
| Fixed pure name 0 | .017361 | −.332092 | .361055 |

The [sharp first record with uniform return](joint_answers.md) gave .347821 for the last column. Restarting **both** G and H with a fresh GH lottery gives zero, using another sample of the source. The numbers are expectations under supplied detectors, without a sample precision claim.

## Why a fixed replacement cannot remove the gap

Let τ be the **conditional** pair of memory and G just before the last GH, at the reference. Put T=∂ₛτ and ω=(I₃+X)/4 ⊗ (I₃/3+Y)/2. The first factor is the marginal on the memory. Averaging X alone gives the second marginal in this product for every p. The launch pair GH has eigenvalues at least 1/18 throughout the tested p interval. The first DG followed by tracing D maps the identity on G to (I₃+3X)/2. GH preserves the lower bound, GI with uniform I preserves it, and the second DG can halve it. Hence τ≥I₉/72. Passing G to a fresh σ through the last GH costs at most one more factor of two, giving full support even for a pure replacement.

For R=τ and R=ω, direct rational arithmetic gives

    tr(T R⁻¹ T) ≤ 2,      tr[(τ−ω) R⁻¹ (τ−ω)] ≤ 1/18.

The tests multiply the exchange matrices with X the first basis ray and Y respectively the first, second and equal superposition of all three. Their squared overlaps 1,0,1/3 cover the complete launch menu by common unitary symmetry. Both quadratic bounds survive interpolation of R and any fixed channel on G. Indeed for either numerator Z, the block with diagonal R, Z R⁻¹ Z and off-diagonal Z is positive. Average the blocks or apply a completely positive trace-preserving map to every block. Take the Schur complement and trace. For a restricted output use its common support.

Write primes on entropies for the drive derivative and use τ, ω, T also for their images under the same final channel. Replacing log τ by log ω in −tr(T log τ) leaves only the first answer's entropy slope −ln(2)/2 after averaging X. The other marginal derivative averages to zero for each Y. The channel may depend on Y but must be independent of X, the drive and the stored colour.

The replacement error has magnitude at most 1/3. Integrate the derivative of log along R=ω+t(τ−ω). In its eigenbasis the derivative multiplies entry ij by the positive divided difference of log on the eigenvalues a,b. This is bounded by (1/a+1/b)/2 by convexity of the reciprocal. Cauchy–Schwarz with these weights bounds the error by √(2/18). Thus

    h′+S′ ≥ ln(2)/2 − 1/3 > .01324.

**2b · Scope.** This excludes the proposed two-answer entropy balance for a passive first memory. A feedback operation that uses that memory again, a replacement correlated with the first launch or a different regional register needs its own comparison. The repeated-name statistic is a delayed local source reading. It supplies no independent proper area or clock calibration.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.held_answers"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_held_answers"
~~~
