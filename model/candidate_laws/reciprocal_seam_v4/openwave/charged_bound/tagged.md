# Can three replies travel together and still carry a private answer?

**On a prepared v4 quartet, all three positive reports together recover a secret that any two miss.** At count 84 the predicted chance of recovering it with all four charges compact, the centre negative and the group moving forward is at least **33.34%** over the calibrated launches below. If one colour report is lost, at least **19.63% of all launches** pass the same positional and charge test but yield a wrong or missing answer, even with the best reader of the remaining two colours. These are simulated follow-ups.

[Calculation](tagged.py) · [Predicted records](tagged.json) · [Independent checks](test_tagged.py) · [Private-answer test on one excitation](../row_04/SCOPE.md) · [Launch calibration](phase.md) · [Row 13](../row_13/README.md)

## Ask the holders

Use the [enrolled guide](README.md#a-measurement-on-the-guide), centre index 1025 at holder 1375516533, launch indices 1019–1031. Each holder counts its continuing records since release including waits, seven per sweep. Leave both exits open and all 2,048 links enrolled. Use zero exterior and the signed prefixes in thirds. One lower answers −3 and three positives answer +1 each. Use a fresh copy per stop and setting, with no intermediate reports.

At release choose a private number k uniformly from 0, 1, 2. Designate colours 1, 2, 3 as digits 0, 1, 2. In increasing order of positive positions prepare equal **coherent** amplitudes on all nine triples whose digits sum to k modulo three. Use the same colour preparation on every position alternative. The source keeps the question hidden and the receiving teams have no side information. Each positive holder can report a digit. Add all three reports modulo three and compare with the source after committing the answer.

This is a new supplied internal preparation on the [moving launch](phase.md). It permits repeated colours and coherence across different colour counts, with equal electric charge. Its charge and position predictions match the earlier symmetric preparation. The old requirement of exactly one of each colour permits only one symmetric vector, leaving no private choice on that vector. The ten colour multisets here use the same local exchanges. There are no added dynamical labels. The test assumes calibrated colour operations and a source retaining no record of which triple occurred.

Compare the following **joint** events. The mean position uses all four locations. Compact means that seven consecutive holders cover all four. A negative centre means the charge within one site of the mean is negative. Forward requires both the negative and the mean positive position to advance at least two sites from 1025 in the selected direction. The exterior test adds a positive report past the entire thirteen-holder launch interval in that direction. That receiver had only vacancies at release.

| Event | Ideal +π/8 | Ideal −π/8 | Complete answer, floor | Wrong or missing after one loss, floor |
|---|---:|---:|---:|---:|
| Compact, minimum over 0–84 | .711015 | .707217 | .59018 | .35088 |
| Compact and negative centre, minimum over 0–84 | .513771 | .499084 | .37752 | .22318 |
| Both and forward, count 84 | .471206 | .453176 | .33343 | .19635 |
| All three and exterior, count 84 | .099477 | .115619 | .03844 | .01867 |

Every number counts all launches. The first two columns give ideal event probabilities. The last two give separate lower bounds for complete and impaired receipt. The forward joint event has probability below .08225 at release over the same calibrated class. The exterior event is impossible at release. These comparisons establish delivery at separate appointments. They trace no individual positive through intervening exchanges.

## Why any two fail

For the ideal answer write

    V|k⟩ = (1/3) Σ_{x+y+z=k mod 3} |xyz⟩.

Every permutation fixes V. A positive pair exchange thus contributes zero exchange price. A move past a vacancy or the lower moves the common vector intact. The electric readings depend only on the signed locations. Hence free evolution on this code acts as the symmetric spatial evolution times the identity on the three-dimensional input. This statement holds for arbitrary superpositions, all waits and every allowed order of these contacts.

Trace out any one positive. The remaining pair has matrix entry 1/9 between two ordered pairs if their digit sums agree modulo three and zero otherwise. This matrix is independent of k, even for a joint coherent reader. The positions and fields give no additional information when the spatial source is independent of k. On such launches an erased digit leaves at best a one-third chance of getting k right on each accepted charge record. Choose which report to lose by position or charge only, for example the furthest forward on the exterior test. An erasure chosen after reading the digits, an early copy of the answer or a side channel could invalidate the bound.

One can also dispense with coherence between different multisets for this **classical** test. Choose a uniform allowed ordered triple and prepare its normalized symmetric sum over distinct orderings. After one loss the reduced pair matrix then retains only elements between permutations of the same pair, still independent of k. The complementary test below uses the coherent source.

## Does the phase survive too?

Repeat on a second basis. Put ω = exp(2πi/3) and |fⱼ⟩ = Σₖ ωʲᵏ |k⟩ / √3. Direct expansion gives V|fⱼ⟩ = |fⱼ⟩ ⊗ |fⱼ⟩ ⊗ |fⱼ⟩. On these copies every positive holder measures in the Fourier basis and all three report j. A hidden copy of k destroys this property. It preserves every sharp sum and charge statistic while reducing correct Fourier answers to one third. The two-holder secrecy statement applies to the sharp questions only. The quantum input survives on the complete code. No recovery of an arbitrary quantum input after losing a holder is implied.

The proof follows the three checks of [row 04](../row_04/SCOPE.md) with a different apparatus.

* **Identity.** Both local answer tests above are exact at every separately chosen wait under the common spatial preparation. A frozen copy can pass them.
* **Spatial contrast.** Through count 84 every occupied holder lies in 997–1056. Sum odd exchange probabilities on the guide, measuring the whole swap with its write on separate copies. Fix the other three positions and vary the leftmost over at most 57 slots. Include the outward step to its vacant neighbour, where the starting amplitude for this difference is zero. Each difference d of adjacent amplitudes contributes ‖d‖²/2. By telescoping and Cauchy the sum of squared amplitudes is at most (57·58/2) Σ‖d‖². Sum over choices of the other reports. Repeat at the rightmost end, which uses disjoint pairs of words. Thus the odd sum is at least 2/(57·58) throughout. The proof also works with vector amplitudes.
* **Coherent change.** Grant a calibrated whole-copy swap test including link records between independent copies stopped at m and n. Its odd probability is (1−tr ρₘρₙ)/2. For the pure reference source it vanishes at equal ages. One sweep apart it is .177452 or .178485 for the two directions at every age. Periodicity gives Uₙ₊₇ = Uₙ U₇, so the same one-sweep launch overlap applies. A frozen copy gives zero. Marking all signed positions at release in an unread record gives .497296 at equal ages thereafter, from the sum of fourth powers of launch amplitudes. This test requires coherent comparison of copies, a stronger apparatus than the three-holder local reconstruction. It certifies no duration in seconds.

## Robustness and separation control

Independently for each sharp question require the [phase-sensitive price](phase.md#why-one-launch-comparison-suffices) at the stated angle to be at most .14180. Allow the spatial input to vary with the question, including mixtures. Require the specified V encoding and common declared support. Restricting to the symmetric factor gives exactly the same price matrix as in the earlier launch proof, including outgoing contacts. Thus each spatial input has squared overlap at least F = .9850107… with the common ideal reference. Purify each input and use matching orthogonal flags for the hidden questions. The mean overlap amplitude of the flagged ensemble is at least √F.

For an effect with ideal probability p use the [overlap inequality](phase.md)

    L(p) = max(0, √(Fp) − √((1−F)(1−p)))².

For a complete reader use L(p) on the charge gate itself. For an erased reader take the joint event of a pass on the same charge gate and a wrong or missing answer. Its ideal probability is at least 2p/3 for any fixed strategy, so L(2p/3) bounds it even with question-dependent spatial errors. This allows leakage through motion without assuming that the imperfect launch preserves exact secrecy. The numerical schedule rounds the four ideal minima down to .707, .499, .453 and .099. Errors of the launch price meter must fit inside the stated price limit. No terminal sampling precision is assumed.

As a separated control put the same code on the [separated launch](harmonics.md#how-to-make-the-separated-comparison). This preserves all three answers and matches twelve complex delay readings of the positive-direction reference. The four reachable regions remain at least 316 links apart, giving zero on every compact gate. Conversely erasing a positive report after the charge comparison leaves the charge statistics intact and spoils the answer. Both ingredients matter.

These are three required reports in a supplied collective code. The result establishes neither three individually tracked quarks nor proton and neutron identities, a conserved breakup threshold or permanent compactness. The moving preparation and contrast tests were chosen after earlier guide results were known.

## Replay

Release `20261203-electric-seams-v1`, Level 202, radius 13,952, seed 2026120202. Manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Guide SHA-256 `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. The checks assemble all 540 labelled words on five holders from ten registered inventories. They verify the code through three sweeps, enumerate charge gates independently and check the pair and sign bounds.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_bound
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$m.tagged"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_tagged"
~~~
