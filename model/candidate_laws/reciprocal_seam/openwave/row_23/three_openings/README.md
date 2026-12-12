# Can two local signals disappear while all three openings still interact?

**[Why does the lowest work reading jump?](../charged_edge/README.md)** Move a visitor among 66 sites. At four of them a different charge placement becomes cheapest. A separate exchange at another contact detects the switch. Moving one return charge removes all four switches. When observers keep the same placement or count all initial work readings for the reversal, the extra response vanishes. The selection explains this apparent change of strength. A change in the coupling itself remains open.

**Yes.** At record 383 the two local fringe lengths are 0.000990 and 0.000432. Comparing the three groups’ reports gives a joint fidelity of at least **0.944595**, above **0.580298** for any mixture in which some group is separate on each trial. Erasing a third group's phase loses this test. The same records bound a different question. An extra passive interaction in the band of the three observed charge beats can carry less than **6.85 parts per million** of any of the three static cross terms under the assumptions below.

The third charge participates in a genuine joint phase comparison. It supplies no detectable change in the calibrated interaction strength. No onset from a lightest charged excitation has been established. This is an exploratory follow-up with no OW23 promotion.

[Predictions](result.json) · [Detector](study.py) · [Tests](test_study.py) · [Phase derivation](../released_onset/PROOF.md)

## Which records?

Use the three actual Level 1 strict contacts of release 20261203-electric-seams-v1, seed 2026120113. The manifest SHA-256 is af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3. The pinned input is row_23/released_onset/records.json. The archive supplies the chart and openings. The charge comparisons, subsequent free evolution and sharp calibration are simulations on matched copies, already available before this analysis. These are probability calculations with a separate sampling plan.

At A = 1–3, B = 10–11 and C = 25–66 retain both locations and both private coins. Release all three together. No new primary service, exchange or intervention occurs during the wait. The holders compare equal counts of continuing local records under c2, c3 and c6. Use the c4 phase and c5 vacuum, the earlier balanced preparation and the change from its reference. At detection, one group applies its c1 return and the other two read their charge locations. Vary the group and phase mask on fresh copies. Every address pair enters with weight ¼. No branch is discarded. Use the dressed logical readout of released_onset/PROOF.md.

For receiver i and fixed other bits b, write p₀,p₊,p₋ for blank probabilities at masks 1,+i,−i. Then

    zᵢ(b) = 2p₀−1 + i(p₋−p₊)
    φᵢ(b) = −arg[zᵢ(b,n)/zᵢ(b,0)] = Mᵢᵢ(n) + 2 Σⱼ≠ᵢ Mᵢⱼ(n) bⱼ .

Use 00 for the diagonal, 10 and 01 for the two differences. Hold 11 and the reverse direction for checks. Residuals are below 4 × 10⁻¹² radians. Lift phases continuously on the branch with true successive changes below π and enough margin for error. The largest observed increment is 0.103 and the smallest conditional fringe exceeds 0.9415. A small unconditioned fringe never appears in a denominator.

An independent prediction uses Eᵢⱼ(t), the real seam change at i from a sharp transfer of three thirds at j, and θ from the isolated first turn. The free quadratic step gives Mᵢⱼ(n) = (θ/3) Σ₀≤ₜ<ₙ Eᵢⱼ(t) by the accumulated-phase identity of released_onset/PROOF.md. The largest discrepancy through 1,024 waits is 7.36 × 10⁻¹⁰. This calculation removes the known propagation, geometry and pulse shape. There is no fit to a three-group phase. The ordinary stationary slopes L follow from the separate optical and first-turn bank in released_onset/prediction.py.

## A test for genuine three-group coherence

Choose the nearest wait to π/(2|Lᵢⱼ|) for each pair. This predicts a sign change from a charge at j. Compute the target phases from the sharp comparison alone. In the dressed three-bit readout let V multiply word b by exp(−i bᵀM b). The target is V applied to three equal superpositions. Its three commuting checks are V Xᵢ V† with Xᵢ the bit flip. Each check is the average of Re[zᵢ(b) exp(i φᵢ(b))] over both other reports, here using the predicted phases for φ. A failed target fails at least one check, so the fidelity is at least 1 − Σᵢ(1−checkᵢ)/2. The test needs trusted local logical measurements on identically prepared copies.

Across the split i versus the other two, the largest squared Schmidt coefficient of the target is (1 + ∏ⱼ≠ᵢ |cos Mᵢⱼ|)/2. Trace the other two bits to obtain equal diagonals and a product of two phase averages off the diagonal. Maximizing the coefficient over the three splits bounds every convex mixture of preparations separable across any of those splits. This argument uses the target solely to design a witness. The source need not be pure.

| Wait | Predicted pair | Fidelity floor | Biseparable ceiling | Copy C's location |
| ---: | --- | ---: | ---: | ---: |
| 383 | A–B | .944596 | .580298 | .467822 |
| 459 | B–C | .954513 | .567113 | .472025 |
| 645 | A–C | .933359 | .764728 | .458608 |

Copying C deletes its interference but preserves the two other conditioned measurements. Shuffling the location reports independently of the receiver preserves all local fringes and also fails. Coherence is certified on the dressed group measurements. No inference about bare stocks or spacelike separation follows.

For a sampling plan choose masks 1,+i,−i with probabilities ½,¼,¼. Score a blank as +1 and every other outcome as −1. Multiply that sign by twice cos φ, sin φ or −sin φ respectively. These bounded scores average to the checks. With N = 8,192 independent trials per group and wait, the one-sided Hoeffding cost on fidelity is 1.5√(8 log(300)/(3N)) = 0.064635 rounded up, simultaneously over three waits with 99% coverage. Each predicted margin exceeds twice that cost. Under the nominal probabilities an adverse deviation exceeding this cost at any wait has probability at most 1% separately. The calibration and measurement model are held fixed.

## Could opposite screening terms have escaped?

Consider this explicit class of phase responses with x an angular frequency per local record,

    M(n) = nL′ + ∫ sin(nx)/sin(x) dΣ(x),       0 ≤ x ≤ π.

Use continuous endpoint limits. The static matrix L′ is unrestricted. Each spectral increment dΣ must be positive semidefinite as a matrix. This includes stable line responses of the free displacement type with reciprocal couplings v giving positive multiples of vvᵀ. For the registered chart each mode contributes θ rrᵀ with r the three real seam components. The off-diagonal terms can have either sign and there is no line-count restriction. Positivity for general materials, nonstationary apparatus or aliased signed responses is an extra hypothesis. Stable offsets are subtracted at launch. A linear drift drops out. Uncontrolled curved local phase drifts could hide the effect.

Take B = [0.05,0.08] radians per record, covering all three isolated charged beats, 0.06029, 0.06154 and 0.06952. The first optical frequency is 0.36601. This band is a test choice. The three beats describe charge alternatives, with no proof they exhaust the charged spectrum. Use a nonnegative filter

    Q(x) = (1−cos(40x)) [Σ₋₆≤ⱼ≤₆ cos(jx)/13]³² .

On B the first factor is at least 1 and the average cosine at least 1−7x². Thus Q ≥ 0.23 there. For Laurent coefficients cⱼ of Q take wₙ = cₙ₋₁−cₙ₊₁. Multiplying by sin x proves Q = Σ₁≤ₙ≤₂₃₃ wₙ sin(nx)/sin(x). Integer arithmetic checks Σ nwₙ = Q(0) = 0 and Σ |wₙ| < 0.061. Consequently

    D = Σ wₙ M(n) = ∫ Q dΣ  ⪰  0.23 Σ(B).

This bound needs no numerical subtraction of the chart or its spectral lines. For every partition of B apply |Σᵢⱼ(I)| ≤ √(Σᵢᵢ(I) Σⱼⱼ(I)) to each interval I and use Cauchy–Schwarz on the sum. The total variation of the off-diagonal spectral weight on B is at most √(Dᵢᵢ Dⱼⱼ)/0.23. This is why measuring the two self phases is useful even when two signed cross terms cancel exactly.

The largest absolute D entry is below 8.1 × 10⁻¹⁵. Assuming probability error at most ε = 10⁻⁸ and measured visibility above 0.90, the phase error including launch is at most 2 asin(2√2 ε/0.90). Multiply by 0.061 and allow 10⁻¹² for arithmetic. Each pair's band weight is then below 1.668 × 10⁻⁸, or less than 4.07, 6.85 and 4.88 parts per million of |Lᵢⱼ| for AB, AC and BC respectively. The relative comparison uses the calibrated static slopes. This is a conditional calculation tolerance, with no shot-count claim at that accuracy.

For a resolving control transfer η vvᵀ from L to a new oscillator at the lowest isolated beat λ. Add η vvᵀ[sin(nλ)/sin λ − n] and the associated loss η vᵢ²[1−cos(nλ)]/sin λ to each exponent's attenuation. This preserves the phase at records 0 and 1. With v = (1,1,1) choose η = 0.01 |L_AC|. The new line reduces that static coupling by 1% and changes D_AC by 1.8753 × 10⁻⁵. For a geometric wait weighting with continuation q = exp(−s), the oscillator correction relative to its static limit is (1−cos λ)/(cosh s−cos λ). This follows by summing the two series and dividing by Σ n qⁿ. Its half rate is acosh(2−cos λ), close to λ. The control has a genuine added scale.

With two independent lines at the same λ and v = (1,1,0),(1,−1,0), all mixed phases are unchanged. The local filters each detect 3.7506 × 10⁻⁵. Both controls alter the model for sensitivity checks only. A dark mode, signed diagonal cancellation outside the positive class, a different phase branch or a different physical interaction remains possible.

## Replay

From the reverse-engineering-reality root, omit the mounted flag to use the bundled archive only.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_23.three_openings.study --mounted
    .venv/bin/python -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_23.three_openings.test_study

The tests rebuild the free spectrum from the area chart, replay all 64 joint matrix entries at each selected wait, check the three Schmidt bounds and randomized scores, verify the filter polynomial and test an oppositely oriented response and a detector with zero fringe.
