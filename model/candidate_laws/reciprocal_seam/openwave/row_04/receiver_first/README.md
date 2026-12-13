# Can the receiver finish before either opening resets?

**[Can eighteen delays test an entire flight?](../clocked_impulses/README.md)** Compare an early and a late pulse. The simulation gave two unexpected clicks in 525,769,130 successful preparations. Only 0.680% of attempts prepare the test pulse. Combining eighteen delays covers every wait through 262,145 counts. For one calibrated quantum the simultaneous 99% lower confidence bound on retention exceeds 99.12%. The test requires a repeatable process and unchanged blank reference. It can miss a device that converts two quanta into one.

**Yes.** At the appointed count ask 52–56 to make their comparison first. At the other end, 5–21 try to undo their opening only after the receiver has finished. The partners at 14–32 report which end has the charge. Interchange the two source roles on fresh copies. The two signed products at 20,857 on vacuum for the first source are **0.931306** and **−0.068694**. Their difference is one. No pause at a restored source is necessary.

The same local electric contact can also transfer one chosen wave to a supplied oscillator. A wrong answer now shows up as a failed trial. The ideal model predicts zero failures on each of **756** settings. If 100,000 independent trials per setting all pass, the simultaneous 99% lower bound on retention for arbitrary superpositions of the four addressed words exceeds **94.96%** with both ends checked. This is a sample requirement conditional on exact instruments. No experimental counts at this precision were collected.

[Design](DESIGN.md) · [Replay](measure.py) · [Predictions](result.json) · [Independent pulse and sign checks](test_receiver.py)

## What is shared across the experiments?

Use exactly the [public openings](../two_returns/README.md#one-public-preparation-three-choices-at-the-end), incident vacuum or single supplied quantum on one of 26 lines, both orientations s and all 14 appointments n. Keep both orders and all outcomes. This is a simulated Level 1 comparison on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the chart. It contains no such detector trials.

Use a common preparation and release up to n on each participating observer’s continuing c3 and c6 records. Choose the test independently there. No detector acts during the tested flight. During detection every material location still has one stock. By the [quiet rule](../WeakRelease.lean) another primary encounter cannot reopen the pair. A returned blank first permits reopening **after** the last reading needed from 52–56. Keep the free rotation running throughout detection. Neither a schedule index nor a sealed journal supplies the clock.

Write a for the tested contact’s write and b for the partner’s, with the [calibrated sign](../../row_23/private_transfer/README.md) already included. Set x = Rⁿa, where R is the calibrated diagonal rotation per record. On the stationary-gradient convention the target for incident number word j is

    U (|++⟩ ⊗ |j⟩),    Uₕᵧ = exp(i s n I (h XOR y)/12) D(Rⁿ(h a + y b)).

Here h,y are move bits and I is the independent [stationary bill](../../row_23/dressed_scale/README.md). D is the displacement operator. The [released phase](../capture/PROOF.md) supplies the sign. The independently calibrated a and b have real mutual products line by line. Hence the off-diagonal stay-from-move block of the desired conjugated X test at fixed partner report y is

    exp(−i s (1−2y) n I/12) D(−x).

The 26 number tests are the projectors on the specified occupations after removing the predicted translation conditional on both charge reports. Together with X at each site these are 28 commuting pass projections, since they are ordinary independent projections in the same U frame. Their intersection has rank one. Their interpretation requires the calibrated four-address support. Include a check for that support or count leakage as a failure.

## Using the existing two-level pointer

At n read the other charge y. Use its report for a local turn at the tested source, assuming a classical message within the detector interval. After L = 1019 counts set d = R⁻ᴸa and ξ = d − x. The [53 real weights](../../row_23/private_transfer/study.py) give zero sum and i wᵀ conjugate(A) = ξ for the electric rows A. The [binary pointer](../local_flight/README.md#calibrate-a-local-probe) starts along +X. Its two arms act as D(−ξ/2) and D(ξ/2). A common phase from time ordering cancels. Only then perform the c1 echo. Report +1 for blank and −1 for any nonblank.

Use the source turn exp(−i θ), θ = s (1−2y)(n+L)I/12, for X and multiply that turn by −i for Y. Take X at both instruments on one bank and Y at both on another. Subtract the two product means. The identity XX − YY = Re[(X+iY)⊗(X+iY)] picks the move-to-stay term and the pointer coherence with the same orientation. Pull the echo back to detector start. Its displacement is −d. The detector part of this block is exactly

    D(ξ/2) D(−d) D(ξ/2) = D(ξ−d) = D(−x).

The two Weyl phases cancel for any record entering the detector. The turn cancels the additional stationary phase over L and leaves the required phase at n. The independent check tests noncommuting kicks on unrelated inputs. The difference of means can have sampling noise even at perfect retention. For the number tests on other copies use the [earlier binary instrument](../../row_23/private_transfer/README.md) with both charge reports. It needs no return. Thus the whole earlier comparison survives without a hold, at the cost of a phase message or equivalent extra quadrature settings.

As a control, reset first as in the [older ordering](../two_returns/README.md#does-the-travelling-signal-keep-the-joint-information) but allow one immediate primary service on the restored double with no intervening rotation. On blank trials this adds a displacement 0 or a with equal probability after tracing the new address. The earlier pointer measures D(a−x). The extra factor in the complex score is (1 + exp(−2i Im(a†x)))/2. Its real part on target is cos²(Im(a†x)). Some failures are tiny. At n = 0 this control is indistinguishable. Service after a completed receiver-first experiment cannot change the recorded signs.

## Turning one failed prediction into a count

For this stronger apparatus, 52–56 bring **one** calibrated oscillator with canonical coordinates Q,P, local phase rotation and quadratic operations. Require a number test on that oscillator. All interactions with the field use just their electric reading. The meter can disturb later radiation. We calculate its action on the record present at n.

Work in coordinates r = (q₁,…,q₂₆,p₁,…,p₂₆) with [q,p] = i. Use the freely rotating coordinates referred back to n. Each block lasts 1020 comparisons with 53 couplings at the old offsets from 0 to 1019. In block k choose weights on electric rows eₜ with zero sum to reject the charge-dependent static part. Their weighted sum is a requested real linear form H on r. For q(u) of a unit wave u it has coefficients (Re u, Im u). Use i u for p(u). Adjust u by R to the power 1020k for the existing inverse calibration.

At each sample apply exp(−i wₜ Eₜ z) with z one fixed meter quadrature over the block. Put J = [[0,1],[−1,0]] with identity blocks of the appropriate size, and let v be the coefficients of z. A pulse advances r by J eₜᵀ wₜ z and the meter by Jv wₜ Eₜ. Earlier field kicks feed into later samples. The extra meter shift is Jv γ z where

    γ = Σ_{t>l} wₜ wₗ eₜ J eₗᵀ.

Apply the local inverse shear exp(i γ z²/2). This leaves exactly the coupling to H. This correction matters. With vacuum field and meter, omitting it gives false counts on **every** line. The replay computes 1 − 2/√det(1 + B Bᵀ) for the two final meter rows B. This follows by integrating the two centred Gaussian Wigner functions with covariances B Bᵀ/2 and 1/2 times identity. The largest absolute γ exceeds 326. Exact cancellation is a strong instrument assumption.

Use three successive (H,z) choices

    (q(u), P),    (p(u), −Q),    (q(u), P).

Substitution sends the input field mode into the meter and minus the initial meter into that mode. All orthogonal modes are unchanged in the rotating description. For a number trial take u to be the selected frequency. Subtract its expected displacement on the meter using the two reports. Read its number. No echo or feedback into the flight is necessary.

For an X trial take L = 6120, d = R⁻ᴸa. Use

    u = (d−x)/‖d−x‖,    λ = 1 + ‖d−x‖/(u†x).

Equality of the two norms gives |λ| = 1. For equal vectors use identity. Extract u, rotate the meter by −λ as a complex multiplier and exchange u a second time. The meter exits reversed and independent. The field action in rotating coordinates is V = 1 + (λ−1) u u†, with V x = d. This is a passive rotation on **one** wave. It is fixed before seeing either address. Pulling the subsequent echo D(−a) through the free rotation and V gives D(−x) on any input. Use the same source turn with this L. Now **one** blank sign measures the conjugated X. The inverse maps the complete measured operator, so it cannot turn arbitrary incoming records into passing ones. The direct test multiplies individual pulses with an arbitrary static offset and checks even the outgoing memory.

## What would the trials establish?

For a fixed n, orientation and incident word, choose uniformly among 28 tests on fresh independent copies. Let p be the resulting miss probability. The failure probability against the entire target is at most 28p by the commuting union bound. Loss of coherence on both addresses gives p = 1/28. Changing one incident line to a different line gives p = 2/28. Adding just one flight rotation while keeping the static phase unchanged gives p above **0.000473** from the two echo terms alone, for all 756 settings. An identical coherent replacement can pass.

On N trials with zero misses, a simultaneous upper limit on joint failure is

    η = 28 [1 − (0.01/756)^(1/N)].

This follows by inversion of the all-pass probability and a union bound. At N = 100000 the result is below 0.003146. Apply the [address-preserving filter proof](../two_returns/README.md#which-superpositions-follow) on the same channel without preparation-dependent memory. Arbitrary superpositions at fixed incident word have retention at least 1−4η with ideal preparation or 1−16η when the incoming preparation is itself qualified this way. The second bound includes error at both ends. A claim about radiation alone needs the stronger hypothesis of an untouched address reference apart from the known phase. With minimum Schmidt weight above 0.0000768 the two-end bound 1−4η/0.0000768 reaches 95% only at **327,635,332** all-pass trials per setting under this conservative rule.

These are exact-instrument implications. The numerical checks below 10⁻⁹ concern matrix entries, not a uniform detector bound on unbounded fields. A justified upper bound on the average false pass rate must be added to p before using the inference. The supplied oscillator, turns, number readout, phase and clock calibration are substantial. The [two selected contacts](../two_returns/DESIGN.md) minimize individual stationary costs. The second doubles the number of address alternatives and gives a conditional phase comparison. The [field step and calendar](../../../SPEC.md#declared-construction) are supplied, with alternatives discussed in the [row review](../../ROW_REVIEW.md). The present detector calculation cannot establish their independent selection. Appointments include 262144 and the next comparison. This strengthens the radiative test. It establishes no free motion of a material body or intrinsic change in interaction strength.

In the receipt divide scaled readings by `unit`. The two products are XX, YY on vacuum in contact order, phases are arguments of λ in radians and the late bound uses the worst incident word. From the repository root run

    p=model.candidate_laws.reciprocal_seam.openwave.row_04.receiver_first
    .venv/bin/python -B -m "$p.measure" --mounted
    .venv/bin/python -B -m pytest -p no:cacheprovider -q -W error -o consider_namespace_packages=true --pyargs "$p.test_receiver"

## How accurately must the local correction be set?

This extension was developed after seeing the large correction. Keep ideal timing, weights, address support, vacuum meter and number and sign readers. Allow **each** block to leave an unknown residual shear with absolute coefficient at most δ, fixed independently of the incoming wave. For the same hypothetical all-pass record the two-end address bound still exceeds **94.40%** at δ = 0.0001 and **88.06%** at δ = 0.001. No restriction on the occupation of erroneous incoming radiation is needed.

1. First bound the action of a faulty detector on the **right** inputs. In either exchange the three meter variables z, up to sign, pulled back through earlier ideal blocks are the initial P, Q+q and p for that exchange. For the second exchange the occupied input and vacuum have exchanged roles, with one phase rotation. On the target subspace with the correct occupations in each address sector, the selected mode is displaced by at most 0.27. Before displacement its reduced number distribution is supported on zero and one with no coherence. Thus any centred quadrature has variance at most 1.5 and fourth moment at most 3.75. Adding an independent vacuum quadrature gives bounds 2 and 9. The mean is below 0.4 in magnitude and centred odd moments vanish. The raw fourth moment is below 9 + 12·0.4² + 0.4⁴ < 12. This bound holds on superpositions since the orthogonal address words separate the sectors. A number test needs only the right input on the selected line.
2. A residual exp(−i ε z²/2) changes a vector by at most δ√12/2 in norm, by integrating its generator. Telescope with ideal earlier operations and actual later ones. A perfect pass or fail can flip with probability at most 27δ² for three blocks or 108δ² for six.
3. For a number test fix the reported address. Denote the three signed residuals by e,f,g. The measured quadratures are exactly P′ = p−f(q+Q+eP) and Q′ = q+gP′. The sole meter noise comes from Q+eP, which commutes with the incoming field. Conditioning on its value gives a displacement and determinant-one linear transformation of the field mode. The number-pass effect is therefore a mixture of rank-one projections on this mode, of trace one. Since the correct vector passes with probability at least 1−27δ², the trace on its orthogonal complement is at most 27δ². This also bounds false passes there for arbitrary occupations, including inputs correlated with other modes.
4. For each number test take the whole ideal failure subspace. For each X test take its ideal failure subspace **within** the common number-pass space. The sum of these 28 projections dominates the joint failure projection. Every unit vector v in one such failure space has actual pass probability at most the corresponding bound b from steps 2–3. If ψ is the incoming vector and its actual miss probability on this test is pᵢ, split ⟨v,ψ⟩ using the actual pass and failure effects. Cauchy gives |⟨v,ψ⟩| ≤ √b + √pᵢ. Maximize over v and sum squares over tests. This also works with a purifying reference. The resulting joint failure bound is (√η + δ√918)² with 918 = 26·27 + 2·108.

The test file checks all 27 choices of residuals from −0.001, zero and 0.001 for a number transfer. Other calibration errors still need separate bounds. In particular a time-dependent background or an erroneous contact turn is outside this tolerance.
