# Can a second material pair recover the signal?

**[Can one contact count a trapped quantum?](../local_current/README.md)** At 26 Level 202 openings five pulses separate the oscillation from the steady charge. In the simulation the corrected release succeeds on about 0.22% to 0.29% of attempts. Given success, the detector counts exactly one quantum on that line 94.36% to 98.70% of the time. Recording the address early lowers that conditional chance to at most 2.42%. The detector changes the field. A separate Level 1 test recovers a message with under 2% of the launch work at the receiving faces.

**[Can two pairs recover the signal with the third pair silent?](NATIVE.md)** Use only one sign from the sender. On the three recorded birth sites all six directions clear 80% recovery at later appointments in the simulation. The same native sign settings work for every pair. Each lower stays at its own contact.

**Yes, with one sign from the first pair.** At count 20,857 owners 5 and 21 compare their return with the reports from 14 and 32. In either direction and orientation two ordinary comparisons give a lower bound above **97.13%** on recovery of an arbitrary encoded qubit, even one correlated with another observer's reference. Simulated confirmation on six preparations gives a mean above **98.27%**. Both include sampling at simultaneous 99% coverage on this instrument. Without the first report the second pair alone cannot tell opposite input phases apart.

These numbers concern the charge **and** its associated electric write. Neither lower travels between the pairs. The same fixed address that lets the sender answer is why discarding its report loses the phase. OW04 retains its radiative result. Free travel of material stock remains open.

[Design and order of tests](DESIGN.md) · [Calculation](measure.py) · [Joint counts](result.json) · [Cross-checks](test_signal.py) · [Scalar inequalities in Lean](Signal.lean)

## What the owners compare

Use [the ordinary openings](../two_returns/README.md) on the complete Level 1 sphere of release `20261203-electric-seams-v1`, seed 2026120113. Manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The chart and three birth locations below come from the release. All delivery records are simulated follow-ups.

Start with a double at 5 facing a vacancy at 21, and similarly at 14 facing 32, reversing the latter for s = −1. Place colours at 7, 23, 24, 15, 29 and 35, uppers elsewhere. Prepare the stationary gradient, zero magnetic centre and transverse vacuum. Keep either collar, both service orders and no copy of which lower moved. Absorb the singlet minus in the moved word. Use x,y = 0 for stay and 1 for move at sender A and receiver B. Reverse their roles on new preparations. During the wait only the field evolves. The [quiet comparison](../WeakRelease.lean) preserves the addresses. Match n continuing records on local c3 and c6 clocks. Read the two contacts at this endpoint before another field step, including when an echo would restart an opening.

Z reports stay minus move. X is + for blank on the [c1 return](../../row_23/released_onset/PROOF.md) and − for either nonblank. Y first turns the moved word by −i. The return undoes the addressed electric write. For Z this translation is immaterial to the probabilities. The two translations commute. Count all outcomes.

* To calibrate, open both pairs in the ordinary plus word. On separate copies ask for (sY at A, Z at B) and (Z at A, sY at B). Use their product means a and b. Also keep t, the second bank's receiver mean.
* To deliver, A always sends the one sign m from sY. B asks Z, sX or sY on separate copies without knowing m. Its three decoded readings are m Z, m sX and sY. This is equivalent to applying diag(1,−is), then a Hadamard, then Z if m is negative. The records implement the change of axes. We make no claim to have built a reusable physical output rotation.
* For confirmation, supply independent ±X and ±Y by phase tags on A at release. Use the two sharp Z preparations from a charge comparison at release in separate matched cohorts. Keep both answers. B always starts in the plus word. Test each input on its own output axis. The decoder has no access to the input sign. Nothing is booked during the wait.

## Why two ordinary settings suffice

Assume a common linear quantum channel for these preparations, no side information about the input, trusted dressed axes and the same apparatus on the trials. Address preservation means that on a sharp x the joint evolution, including any unread records, has form |x〉|vₓ〉. This also follows directly from the four-word construction below. Tracing A erases every cross term between x = 0 and 1. Thus without a report every receiver-only experiment factors through a classical Z measurement. Guessing a random correction cannot restore the phase. One binary report is minimal for this class of terminal comparisons.

Write the decoded Bloch vector as u + M r. Pull back its three components through the sign rule. On the two contacts these operators are s YZ, YX and s IY. The first two see only input coherences and have zero mean at the mixed input. The third sees only populations. Consequently u = (0,0,t). On the ordinary plus input Mxx = a. The +Y input is the plus input turned about Z through π/2, which commutes with the address evolution and pulls YX back to XX. Hence Myy = c, the ordinary XX mean. Taking the signed difference of the two sharp inputs gives Mzz = b, the ordinary s ZY mean.

The maximally entangled input fidelity is F₀ = (1 + tr M)/4 by expansion in Pauli matrices. The commuting signs s YZ and s ZY multiply to XX. Their joint minus probability (1−a−b+c)/4 is nonnegative, so F₀ ≥ (a+b)/2. This probability is a mathematical bound. Only the two separate banks are required.

For Kraus operators Kⱼ = dⱼ I + vⱼ·σ, add the Pauli coefficients of Σ Kⱼ†Kⱼ = I and Σ KⱼKⱼ† = I + u·σ to get u = 4 Re Σ dⱼ* vⱼ. For any purification with input marginal ρ and vector r, squared overlap with the ideal output is

    Σ |tr(ρ Kⱼ)|² = F₀ + t r_z/2 + Σ |vⱼ·r|² ≥ (a+b−|t|)/2.

For the six signed axes the mean is (2F₀+1)/3. A measure-and-prepare relay with outcomes wⱼ(I + qⱼ·σ) and returned vectors hⱼ gives (3 + Σ wⱼ qⱼ·hⱼ)/6 ≤ 2/3 since the weights sum to one and both vector lengths are at most one. This comparison requires a common qubit channel and no bypass. Neither the counts nor the bound identify a microscopic carrier.


## Sampling and controls

Use 2²¹ independent simulated trials per setting and seed 2026121604. Each row gives ++,+−,−+,−− counts, sender first. Confirmation order is +X,−X,+Y,−Y,+Z,−Z. Take the product on X and Y, receiver alone on Z and multiply by the input sign. Each correct fraction is half of one plus that mean. For 4 × (3 + 6) signed means, a simultaneous 99% allowance is e = √(2 log(7200)/2²¹) by Hoeffding and a union bound. Deduct 3e/2 from the two-setting bound and e/2 from the six-input average. The probability refers only to these simulated samples. A separate systematic allowance η per signed mean costs another 3η/2 and η/2 respectively.

With no sender report or with an unreversed copy of the sender's address, the model's six-input means lie between .66189 and .66351. Artificially deleting the stationary interaction phase but keeping the radiated waves gives .65924. This last number tests this decoder alone. The stationary contribution matters even when the radiation is weak.

## Appointments fixed by charge prices

Let A,B now denote the signed launch displacements. From [sharp work comparisons](../../row_23/dressed_scale/README.md), write the stationary bill as W₀ + h₁ x + h₂ y + J xy. On the selected preparation J = s × 1774820838715220/1963796597440173183 and h₁ = h₂ = −J/2. More generally remove the measured single offsets by adding n(hᵢ + J/2)/6 to the respective moved phases at readout. These calibrated axes are an extra requirement for general pairs. Corresponding means can also be synthesized from X and Y on separate copies. The sampling bounds above apply only to the original settings.

With d = x A + y B and one-count free rotation R the [return calculation](../capture/PROOF.md) leaves displacement (Rⁿ−1)d and phase

    n J (x XOR y)/12 + Im(d† Rⁿ d).

Take the nearest count to (2l+1)6π/|J| and set the decoder sign to sign(J)(−1)ˡ. For fixed y the x coherence has magnitude exp(−‖(Rⁿ−1)A‖²/2) and angle

    (1−2y)nJ/12 + Im(A† Rⁿ A) + 2y Im(A† Rⁿ B).

The writes have real products on each line. Relative to the intended signed Y extremum the deviation is at most δ_A = |J|/24 + ‖A‖² + 2Σ|Aⱼ Bⱼ|. Interchange A and B for the other reading. Each signed product is at least exp(−2‖A‖²) cos δ_A or its B counterpart. Since the magnitude is independent of the other bit, the receiver bias is at most (1−cos δ_B)/2. This gives **.92867** or better at every such appointment on the original contacts. It uses no particular optical phases. The stationary rate and clock correspondence still matter. A rate error ε radians per count can accumulate nε. Long waits require correspondingly fine calibration.

## Every pair without a competing contact

The complete chart has 105 seams. Of 5,460 pairs, 183 share an end and 315 more have a cross contact that can compete in some orientation. For the other 4,962, keep singles elsewhere and use the same stationary preparation rule, balancing the charge. For directed unit changes D₁,D₂ on the two edges the mixed price is D₁ᵀ L⁻¹ D₂ with the graph Laplacian grounded. The code checks the rational price and its optical cross term. On this chart exactly 391 vanish. Each contains a bridge, with no transverse write there since a cycle cannot traverse it. The residual and phase then factor by contact, so no shared interaction can carry the input in this test.

The other 4,571 have a numerical lower envelope above **.91523** in either direction after calibration. At the first appointment the lowest two-setting bound is **.94234**. The waits range from 124 to 296,989,382 counts, with 4,555 inside the earlier 262,145-count window. These are predictions from the price and the finite optical sum, with floating-point evaluation of the optical terms. They are conditional on retaining the clocks, preparation and axes over the wait. Moving just the colour at 7 to 0 drops the original forward six-input mean from .984231 to .722670. Repricing the axes restores .984231.

## Keep the third birth

Use the three recorded locations 1–3, 10–11 and 25–66, in that order, with the [three-birth change from zero field](../released_memory/PROOF.md) and transverse vacuum. This is a different preparation. Let Gᵢⱼ = Dᵢᵀ L⁻¹ Dⱼ. The third move z contributes δᵢ z = −n Gᵢₖ z/6 at either selected contact i, with k the third. For each i choose tᵢ nearest to δᵢ/π, restricted to even integers if the third report is unavailable. For the pair i,j add the fixed angle n(Gᵢᵢ+Gᵢⱼ)/12 + (π tᵢ−δᵢ)/2 at i. On receipt of z, multiply its equatorial sign by (−1)^(tᵢ z). Do the same at j. The axes precede z. Both equally weighted branches remain. This uses **one extra report** beyond the sender bit.

| Pair indices | Count | Six-input mean without z | With z | Two-setting bound with z, worse direction |
|---|---:|---:|---:|---:|
| 1 and 2 | 383 | .667636 | .904899 | .85241 |
| 1 and 3 | 645 | .820333 | .876106 | .80721 |
| 2 and 3 | 459 | .637448 | .930810 | .89409 |

These are model probabilities. The test independently integrates the electric records of all three launches to check the products and biases in both directions. The unread column tests the specified axes only. No comparison here establishes that a lower moved freely to a new owner, that the archive took the terminal readings, or that the same reference was available on another sphere.

## Replay

From the repository root use `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.material_signal.measure`, adding `--mounted` to check the release on disk. Run pytest on this directory with `-o consider_namespace_packages=true`. Check Signal.lean using `lake env lean` from Lean. Its scope is the scalar implication from the joint minus probability, Kraus expansion and error bounds. The instrument and channel derivations above are separate.
