# Two copies test the distance before release

**The exchange signs reproduce all 21 pair comparisons from the later charge reports.** For twinA and twinB the two-copy phase term is −.09. The squared distance in the reference chart is 1.44 and the second distance is ln 4. The test uses independently prepared copies of the same launch settings. It needs no access to a local two-mode filter.

[Sign readings](neutral_collision.json) · [Calculation](neutral_collision.py) · [Full-sector controls](test_neutral_collision.py) · [Charge comparison](response_ranges.md)

## 2a · Which homes compare?

Use group 4077605815, Level 202 radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. In catalogue order 0…5 the homes are 1359201938, 1359201939, 1359201950, 1359203431, 1359201945 and 1359203430. The enrolled path is 1–0–2–4–5–3. Perform the tests at preparation, before the first free visit. Use fresh copies, common phase conventions and [booked exchanges and signs](../../SPEC.md#switching-contacts). The copies, reversible staging and calibrated detectors are supplied. No timing information comes from these bookings.

The launch has a single vacancy among the neutral slots A = (0,2,3). Call their three positions i,j,k. On separate launches measure the odd probabilities a,b,c on ij,jk,ki. Stage a remote exchange along the path by swapping forward and retracing all but the last edge. Intermediate labels are restored. The two endpoints have equal charge, so all electric readings return under the tree rule. Keep no intermediate label record.

For comparison with the charge calculation let Q have columns (1,−1,0)/√2 and (1,1,−2)/√6 and K = Q†ρQ. Each odd effect projects onto a normalized difference of two positions, orthogonal to the uniform position. Thus

    p = K₁₁ = a       q = K₂₂ = [2(b+c)−a]/3       r = Re K₁₂ = (c−b)/√3.

As a control, the signed ordered comparison Im⟨Sᵢⱼ Sⱼₖ⟩ gives √3 Im K₁₂. The distance calculation omits this fourth reading.

## Two signs across the copies

Prepare the same A input together with an independent input on B = (1,4,5), each register containing two uppers and a vacancy. **This is a separate all-neutral preparation.** The original lower labels at B have been replaced. Supply the corresponding exterior and zero internal fields. Only neutral labels are exchanged. Their link writes vanish. The three strict links 01,24,35 now match the registers. Use all six permutations of B by booked swaps before the comparisons.

For each permutation π record the product of two disjoint exchange signs, pairing positions m in A with π(m) in B. Use all three choices of two links. Sum their means, weight by the parity of π, sum over permutations and divide by six. Call this J. Two links can be read at a time on separate trials. Three simultaneous signs give all the products on one trial. Every sign outcome counts, including outcomes with both vacancies in one register.

To see what survives, write ρ and τ for the two launch matrices. The product of two signs compares the two-site reductions by a swap. For ordered sites i,j in A and u,v in B, reversing u,v changes the mean by

    (ρᵢᵢ−ρⱼⱼ)(τᵤᵤ−τᵥᵥ) + 4 Im ρᵢⱼ Im τᵤᵥ.

Sum over cyclic choices on each register. The diagonal differences telescope. The three cyclic imaginary entries on A sum to √3 Im K₁₂, and likewise for B with block L. Hence J = 2 Im K₁₂ Im L₁₂. The alternating average of the product of **all three** signs gives the same result. A lone whole-register swap measures tr(ρτ) and can include coherence with the uniform mode. The controls exhibit two equal blocks with whole-swap means 1 and 0.

Two links are minimal among cross-copy sign tests preceded only by slot permutations. A single site has a diagonal marginal because the register has exactly one vacancy. The opposite phases (Q₁ ± iQ₂)/√2 have identical site probabilities and identical single-copy odd rates. Pairing the first with itself or its conjugate changes J from +1/2 to −1/2. This minimum excludes the separate ordered phase detector.

## From signs to the two distances

For each arm recover d = det K = pq−r²−J(self)/2 using an independent second copy of itself. For the other arm denote the entries and determinant by primes. Then

    C = p q′ + q p′ − 2r r′ − J
    squared chart distance = [C − 2√(d d′)] / (q q′)
    second distance = acosh[C / (2√(d d′))].

Exchanging reference modes changes the first denominator to p p′. The receipt records these three results in that order for the positive interior examples. They agree with [the separate charge inversion](response_ranges.json) to ten decimal places. If each measured two-sign product mean is accurate to ε, the J error is at most 3ε. Thus ε = .01 resolves the twin sign. The quoted distances are calculated predictions. Inverting near a zero determinant or vanishing reference would need a separate precision test.

**2b · Limit.** This cross-check of the comparison formulas does not choose a proper length standard. It establishes no clock calibration, optical propagation or response of a shared geometry.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.neutral_collision"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_neutral_collision"
~~~
