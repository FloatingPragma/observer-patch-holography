# An energy difference that survives an unknown wait

[The local energy test](modular/README.md) now recovers the material work from two moving labels and independently from returned signals. Five joint outcomes give an exact balance between the parity entropy derivative and the change in the neighbours’ conditional entropy.

**A neutral group of four stocks has a persistent internal energy gap.** Observers can weigh it on one contact. On the fully enrolled Level 4 sphere the simulated difference is **0.962078 to 0.962094 exchange units**. At every age the two preparations have identical load, charge and electric-field distributions. Their odd exchange probabilities differ.

[Design](DESIGN.md) · [Counts and bounds](readings.json) · [Word and energy checks](shell.py) · [Replay](measure.py) · [Sixty-word test](test_shell.py) · [Finite release proof](RELEASE.md) · [Lean identities](Ring.lean)

This supplies a stationary source comparison for [motion](motion/README.md), [light](../../../row_27/phase_source/stationary/README.md) and [clocks](../../../row_27/phase_source/metric/README.md). The three experiments use the same two initial charge arrangements. They have different probe programs. The gap measures internal work. Establishing the body's rest mass, its net translation under a calibrated recoil and its coupling to gravity are further questions.

## What do the observers compare?

Use the whole Level 4 sphere of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The archive supplies wiring. These are simulations with full enrollment, c2 through c6 and the c4 electric factor with no extra linear term. Use the [material exposure and unit-gap hand](../README.md#what-is-measured-and-what-is-supplied). A field comparison is a local record. We have no independent conversion between exchange action and proper time.

Around face 0 take the cyclic order 0, 256, 512, 768, 1024. Keep 0 and the rest of the sphere vacant. In word $L$ place three different colours at 256, 768, 1024 and a lower at 512. Their respective charges are $+1,+1,+1,-3$ in thirds. In $R$ exchange 512 and 768. Give each word its minimum field at fixed divergence with a c5 vacuum. Prepare $(L+R)/\sqrt2$ or $(L-R)/\sqrt2$. Supplying these coherent alternatives is part of the experiment. The face reflection fixing 0 exchanges the two charge arrangements. This equalizes their minimum electric costs exactly. Both alternatives acquire the same free field phase while matter is parked. No launch time is needed to predict the sign of the mean contrast.

Read the odd projector $(1-S)/2$ at 512–768, with the signed electric displacement included in $S$. Every other term of the total exchange energy is identical between signs. With $F_q$ the one-edge overlap for a write of magnitude $q$, the odd probabilities are $(1\mp F_4)/2$. Copying the material word kills the contrast. A read of the charge at either owner alone gives identical statistics in both preparations.

**Calibrate elsewhere.** Compare the two reflected placements with lower at 512 and the vacancy at 0 or 1024. Use the exact 0–1024 swap of the first stock word with the minimum for the second. The colour originally at 1024 goes to 0. The other colours retain their owners. The enumeration in the energy certificate sorts colours only for computing charges. Here the write has magnitude one. The measured low-sign odd frequency gives $F_1$ in 0.9975795–0.9975949. All five rim edges are rotated copies. The [vacuum displacement law](../README.md#predicting-a-displacement-from-two-paths) gives $F_4=F_1^{16}$, predicting 0.9619678–0.9622044 before reading the four-unit contact. Fresh opposite-sign banks there give 0.9620786–0.9620940. The replay draws $2^{38}$ virtual binary outcomes per bank. The Hoeffding intervals cover all six simulated banks simultaneously at least 99% of the time, including probability rounding. They describe count noise conditional on the preparation and numerical covariance calculation.

**Replace the two minima by one local write.** Start in the minimum for $L$, coherently split by the dressed swap and retain the emitted radiation. With $\mu=-2\log F_4$ the sum of the mode means $\mu_j$, the real exchange contrast after $t$ free steps is
$$
 \exp\Big(\sum_j\mu_j(\cos t\theta_j-1)\Big)
 \cos\Big(\sum_j\mu_j\sin t\theta_j\Big)
 \ \ge F_1^{64}\cos\mu >0.8537 .
$$
This follows by comparing the early write with the same write at the meter. The longitudinal phase difference vanishes. The lower bound uses the one-unit calibration. Thus even an arbitrary distribution of unknown ages retains a sign. The [previous source](../../../row_27/phase_source/AGE.md) had a strictly positive longitudinal cost for every exit, so averaging erased the difference. Changing this one preparation property mattered. This second source has a different optical response.

## What if every contact is active?

Free the vacancy as well as the lower. For each of the five possible holes $j$, keep the lower two or three places after the hole, giving words $L_j,R_j$. In this release alone take the equal positive sum over the six permutations of the three colours in each word. The other preparations retain distinct colours in fixed order. The six-permutation sum makes colour-only interchanges quiet. The local four-unit contrast is unchanged. The absolute diagonal drops by 1/2.

Read out which owners hold the vacancy on the rim and the lower at the end. Record an outcome outside the ten words separately. For the launch uniform over the five $L_j$, the independent unit meter predicts a collective gap $F_4+F_1$ in 1.959547–1.959800. Direct diagonalization gives 1.959673. Here are the resulting probabilities for any $R_j$. All contacts exchange briefly before each free field step. The number of steps is $2^{32}$ and the total exposure is $t$. This is a finite bound on the scheduled process. The replay evaluates the implication without iterating billions of updates.

| Total exposure on the hand | Ten-word calculation | Full probability bounds |
|---:|---:|---:|
| 0.4 | 0.145906 | 0.145830–0.145983 |
| 0.8 | 0.498471 | 0.498286–0.498656 |
| 1.6 | 0.999991 | 0.999647–1 |
| 2.4 | 0.504587 | 0.503812–0.505361 |
| 3.2 | 0.000037 | 0–0.001018 |

The unit-gap hand can use two equal half-programs with a fresh hand in the second. Each half then has exposure below $\pi$ and the flip probability is unambiguous. The displayed full-program hand value alone would be ambiguous at 3.2. The appointment count and material gain are supplied. The bounds include all radiation and departures from the ten words. The [proof](RELEASE.md) separates the operator estimate from the simulated calibration. A second calculation keeps all 60 coloured words and tests both the uniform and localized launches.

## Why this does not yet give the Newton limit

The motion around this rim is internal. The [external probe](motion/README.md) initially responds inward, but the sign changes with the wait. A second resonant group changes which transfers can preserve phase. In that exact sector the histogram of distances between the two occupied rims stays fixed. Neither experiment supplies a persistent inward acceleration in calibrated proper range, or a value of the gravitational coupling. OW-26 stays open.

From RER run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.measure --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant
~~~
