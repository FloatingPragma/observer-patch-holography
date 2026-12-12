# Is there a moving line of the neutral group?

**Yes, on the commissioned ten-site ring.** The charge and colour tag travels with the peak of the eight occupied sites. The sign at the centre depends on which trials the receiver counts. It is **+0.38957 e** when the eight sites are contiguous, **−1.23844 e** when they also pass the three charge and colour tests. The first two momentum gains of the isolated line decrease from about **1.90 to 0.73 millionths** of one exchange unit. A positive relativistic mass on this phase ruler would require increasing gains.

[Design and prior results](DESIGN.md) · [Follow-up](AFTER.md) · [Inputs, spectra and motion](readings.json) · [Tagged arrivals](transfer.json) · [Three scalar implications](Band.lean) · [Checks](test_band.py)

## Which object moved?

Use the enrolled circuit starting at 1557806850, ending at 1557806851 and closing back to the start. The replay verifies the [ten links](../../row_02/charged_recoil_grating/closed-enrollment.json) in the Level 202 cut of radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies the contacts. These are ideal calculated observations on new preparations.

Keep the [OW-26 neutral release](../../row_26/neutral_composite_release/README.md) with two each of three colours, two negative lower stocks and two vacancies. Activate the closing contact with the same weight as every other. For the signed outward reading Fⱼ in thirds on link j, load L and whole exchange Sⱼ including the signed transfer, use

    H = Σⱼ [(I−Sⱼ)/2 + 8(Lⱼ−Lⱼ₊₁)² + Fⱼ²/18].

The ten exchanges run together. The face step and outside bookings are parked. One exposure unit corresponds to one radian on the isolated neutral-stock and vacancy exchange hand. The load cost, electric rate, phase control, coherent energy filter and exposure schedule are supplied. An observer would need coherence over the entire stated duration.

A block starting at j occupies j through j+7 in order. Its two empty sites identify its centre j+3.5 independently of the charge signs. A compact block is a terminal result. During release the two empty sites can separate. Continuous monitoring would prevent motion because every single exchange either preserves a compact block's position or breaks its contiguity.

Load the [open eight-site singlet](../neutral_singlet_profile/README.md) with zero flux across the vacant gap. Eight ordered swaps move it one step, translating every electric reading. A coherent sum of its ten translated positions with phase increment 2πm/10 prepares bin m. The [lowest-line filter](motion.py) passes over 99.36% in each bin. The subsequent release uses no position feedback.

Put equal amplitudes on the two filtered lines in bins 0 and 1, with the largest block signal at site zero. At each final exposure read the block start and, on that same block, use the [OW-13 tag](../../row_13/fragment_threshold/JOINT.md). The ordered colour ranks are paired as (1,3), (2,5) and (4,6). Check odd exchange on all three and the three corresponding charges using distinct nearest assignments of the lower stocks. Ambiguities fail. A colour swap within a pair preserves these charges.

| Exchange actions | Most likely block start | Probability there | Most likely tagged start | Probability there with tags |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 0.199543 | 0 | 0.002972 |
| 250,000 | 1 | 0.198378 | 1 | 0.002955 |
| 500,000 | 2 | 0.194907 | 2 | 0.002903 |
| 1,000,000 | 3 | 0.199530 | 3 | 0.002972 |

The [tagged comparison](transfer.py) retains every other outcome. Only about 1.49% pass jointly. The times were chosen after seeing the gap. These are travelling interference maxima across copies. They identify no trajectory of a single labelled particle. A two-line preparation predicts the block probabilities independently as a constant plus a cosine of 2πj/10 minus the energy gap times exposure. Direct projection at every position agrees.

## What the same line carries

Each holder reconstructs charge by subtracting successive signed readings and dividing by three. The zero-bin means below are in units of e. Each column sums the two sites at the indicated distance from the block centre. The final column weights charges by squared step distance.

| Selection | 0.5 | 1.5 | 2.5 | 3.5 | Signed second moment |
| --- | ---: | ---: | ---: | ---: | ---: |
| Contiguous, probability 0.998140 | +0.38957 | −0.93117 | +0.02055 | +0.52105 | +4.51352 |
| Contiguous and all tags, probability 0.014867 | −1.23844 | +0.22055 | +0.66247 | +0.35542 | +8.68098 |

The tag itself permits either sign. Six of 28 lower placements pass the charge test. Lowers on sites 0 and 7 of the block give +2/3 e in the centre. Lowers on 3 and 4 give −2 e. Both can pass the odd-colour projector. The observed sign comes from their weights and those of the other four. An inner positive mean on the larger sample does not identify the tagged centre.

For a separate [coherent probe](probe.py), start on the zero line. Set k = 2πm/10. Use D = exp(ik(j+3.5)) on a compact block at j and zero otherwise. Form Q = Σₐ qₐ exp(ika) on **all** placements from the same signed cuts. The operator (D±Q)/5 has magnitude at most one since the total absolute charge is four. On matched copies use it as an accepted amplitude, erasing the temporary charge and position registers. This is a supplied coherent measurement. It uses no sign from the proposed charge profile. A sharp intermediate location record would change the comparison.

Measure the probability of reaching the lowest line in bin m. Call the amplitudes from D and Q alone d and f. The two probabilities multiplied by 25 are |d±f|². Their [difference](Band.lean) divided by 4|d|² gives the signed real part of f/d. A uniformly neutral control gives zero. The [receipt](readings.json) includes both raw probabilities scaled by 25. The central impulse column conditions on the initial success of D.

| Bin | Gain in billionths of an exchange unit | Lowest-line fraction after centre impulse | Signed response |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0.99814 | 0 |
| 1 | 1,901 | 0.99645 | −0.48582 |
| 2 | 726 | 0.99199 | +0.42859 |
| 3 | 727 | 0.98654 | +1.62402 |
| 4 | 1,900 | 0.98214 | +0.47828 |
| 5 | 1 | 0.98043 | 0 to shown precision |

The signed probe alone puts 0.23475 of 0.89656 total squared amplitude on the first target line before scaling. Selecting the line separates it from substantial internal response. [The kinetic test](../../row_26/vacuum_release/kinetic_shell/README.md) would require m² = A K² + B K for gain K, A ≥ 0 and B > 0. The second gain is below the first, so [monotonicity](Band.lean) rejects that premise before the held third. It also rejects a common rescaling of the linear phase ruler. No limiting long-wavelength law follows from these ten sites.

## Why the line is isolated

In the singlet subspace a compact block has two unlike-load contacts costing sixteen units plus one unit of diagonal exchange. The remaining operator at each translation phase is the eight-site internal problem with an integer flux offset w and three gap links each carrying w. [Integer elimination](measure.py) counts one line below 18.90 at w = 0, also below 18.71, and none below 18.90 for w = 1, 2, 3. Reflection covers negative w. The three gap links alone add at least 48/18 when |w| ≥ 4.

Every disconnected placement has four unlike-load contacts and costs at least 32. The coupling between compact and disconnected subspaces has norm at most one. Each side has at most two contacts leading to the other, each with amplitude 1/2 and an isometric colour permutation. On the complement of the single low compact vector, the [quadratic lower bound](Band.lean) is 18.81 even with those couplings. The variational principle therefore gives exactly one line below 18.81 per bin. This controls separation on the specified guide. The load penalty supplies much of this protection.

The [replay](read.py) includes all 1,260 placements and the five singlet components per electric word. It truncates |Σ Fⱼ| at 46 to propose a vector, checking its image through 50 since a hop changes the sum by at most four. [Integer verification](certify.py) uses the physical singlet Gram matrix. After normalization the energy defect at the printed trial centre is below 10⁻⁸ and its signed mean below 10⁻¹¹. The translation defect is below 10⁻⁸ plus 10⁻¹¹ for the root of unity. The next character is more than 0.6 away. The higher spectrum in the requested character is more than 0.1 away. Thus the norm outside the target eigenline is below 1.2 × 10⁻⁷. Its contribution to the residual mean is below 1.2 × 10⁻¹⁵ by Cauchy–Schwarz. The energy differs from the trial centre by less than 2 × 10⁻¹¹. The replay checks even the small bin-five gain against that error. Tables give rounded values. Probabilities are numerical projections without sampling or clock calibration error bars.

The guide yields a moving neutral signal with a definite electric response. A positive core alone cannot occupy this closed electric problem because the ten charge differences sum to zero. Its return charge and interaction would have to be included. The observed neutral profile, the phase-to-momentum correspondence, identification of the charged partner and a common rest-energy reading still require independent evidence.

## Replay

From the research repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.singlet_band
python3 -B -m "$m.read"
python3 -B -m "$m.transfer"
python3 -B -m unittest -v "$m.test_band"
(cd Lean && lake env lean -j 1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_14/singlet_band/Band.lean)
~~~

Append `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904"` to the first Python command to recheck the enrolled links.
