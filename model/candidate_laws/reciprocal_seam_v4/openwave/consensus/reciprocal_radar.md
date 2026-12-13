# Do return times calibrate the local material action?

**Holders 16 and 12 each recover the same launch response from a recorded round trip.** The contrast of the returned colour changes while the travel interval stays fixed. Taking the corrected half-return as a proper radius at speed one fails a quantitative test. Even spreading the positive action change anywhere along the surveyed link leaves a discrepancy of at least **2.3496 nats per unit change of odd probability** for one of the two proposed regions.

The exclusion assumes both regions use the same nine-channel entropy, the contact action supplies the entire lapse response, and their modular generators have the ball kernel. It tests those identifications together. The measured half-return is in local record counts. There is no independent physical light-speed calibration here.

[Calculation](reciprocal_radar.py) · [Frequencies](reciprocal_radar.json) · [Checks](test_reciprocal_radar.py) · [Duration response](local_duration.md) · [Nine-channel entropy](area_action.md) · [Regional premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253)

## A recorded round trip on the same preparation

Use the simulated Level 1 release 0–16–12. Each holds one colour, a lower stays at 3 and the exterior is fixed. A visits 16–12, then B visits 0–16, alternating. Each holder counts continuing records from release including waits. Write A and B also for the swaps, X = (I−A)/2 and Y = (I−B)/2 for their odd projectors and x,y for the two launch probabilities. Up to a scalar each registered visit is (I+i swap)/√2.

Use the [admitted reference and A variation](volume_response.md) R+tD_A. On the three launches t = −1/52, 0, 1/52, x = 4/13+t and y = 4/13. All single-holder colour frequencies are uniform. The earlier local comparison predicts x = 3−4r from the repeat rate r at 16. The [contact action](local_duration.md#a-balance-for-each-visit) gives a relative duration response 2g x with [g = π/4](../local_energy/BRANCH.md), independently of entropy. The common electric contribution 5/108 drops out of changes on this family.

Take each direction on 16–12. Use fresh copies of the launch for each setting and stopping time.

1. Before A the sender marks one ray M by a phase i or does nothing. Average uniformly over the [twelve rays](volume_response.md#compare-the-two-ends). The responder measures whether its colour lies on M at count 1 and stores the answer. Preserve coherence within the no answer.
2. After B at count 2 the responder measures its current colour. It permutes this known colour to a fresh uniformly random ordinary colour Q for yes, or to its cyclic successor for no. This allows the same protocol when 16 is busy during B. No charge or stock is added.
3. At count 3 after the next A the sender records its ordinary colour. Compare with Q, disclosed after recording. Count every shot. Compare earlier stops on separate copies, using an independent key even when the reply has yet to be made.

The mark, common ray, classical answer memory, local readout, key and colour controls are supplied apparatus. They disturb the probe copies and can take them outside the launch support. Entropy and action refer to the launch. These are simulated follow-ups, separate from the settlement archive.

| x | Repeat r at 16 | Mark minus silent at responder | Mark minus silent at sender, count 3 |
|---:|---:|---:|---:|
| 15/52 | .677885 | −7/312 | −7/624 |
| 16/52 | .673077 | −4/312 | −4/624 |
| 17/52 | .668269 | −1/312 | −1/624 |

The silent arm reads 1/3 in both columns. The sender's earlier key matches are 1/3 in both arms because its record is independent of Q. Delaying the reply by one A,B cycle shifts the comparison to count 5 with the same contrast. The full uniform mixture I/27 makes even the final contrast vanish. At absolute error ε = .0001 per frequency including apparatus, the smallest return exceeds the 2ε difference error. The inferred x has error ≤ 8ε. These are precision requirements for ensemble frequencies.

The raw elapsed counts are 3 and 5. The recorded turnaround waits are 1 and 3. With matched count durations on these two holders and negligible or separately subtracted control time, both corrected half-returns are **one count**. This is a timing observation of the keyed protocol. An earlier record could answer a different question. No common time origin beyond the agreed launch is used.

### Derivation

On sender and responder write T and H for the two copies of the ray projector. At the first visit the pulled-back hit effect is

    U_A† H U_A = [H+T+i(H−T)A]/2.

Conjugate this by the sender's mark I+(i−1)T and subtract the silent effect. The mean of H−T vanishes and the surviving term is −E[H+T−2HT] A/2. The twelve rays give E[H] = E[T] = I/3 and E[HT] = (I+A)/12. Thus the responder contrast is F = x/2−1/6 on any input.

Immediately after encoding, each answer branch is diagonal in the responder's ordinary basis. The commutator part of the pulled-back match effect therefore contributes zero. The sender's pre-contact match averaged over the independent key is 1/3, and the responder matches exactly on yes. The returned match has probability 1/6 + Pr(yes)/2. Thus the sender's contrast Δ is F/2 and **x = 1/3 + 4Δ** in either direction. Delaying a stored answer does not alter this identity.

### A separate comparison with no intermediate measurement

On fresh copies 16 sends the same mark. After A, instead of recording a bit, 12 phases the same ray by z = 1, −1 or i. After B,A the sender asks whether its colour lies on M. Let C_z be the mark-minus-silent difference at z minus that difference at 1. The [integer calculation](test_reciprocal_radar.py) sums the twelve pulled-back effects on the full 27-word space. It gives

    C_−1 − 2 C_i = (x+y)/2 − 1/3.

Each ray projector is an ordinary colour projector or has entries that are cubic roots of unity divided by three. Clearing denominators and using ω² = −1−ω leaves the numerator 2I−3(A+B) over 12. Frequency errors ≤ ε give mean error ≤ 8ε by collecting the common control. This reads the mean of **two launch responses**. It equals the [conserved response q](duration_source.md) on stationary inputs.

At R both contrasts are 1/39. On the [hidden variation](local_duration.md#two-distinguishing-preparations) R+(W−T)/8 in that study’s notation they rise by 3/80 and 3/160 respectively while both neighbouring pair distributions stay fixed at every undisturbed stop. Thus either single contrast also responds to information beyond the pair entropy. If both this direction and D_A preserve proper volume, no differentiable area depending only on one such contrast can give stationarity at R. The hidden direction would force its derivative to vanish, while D_A requires a nonzero derivative.

## A sharp conditional test of the regional material normalization

The [first regional estimate](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1159) requires an independently normalized material response on the same region as the entropy. At R the six even channels each have probability 3/26 and the three odd channels each 8/(3·26). The resolved entropy slope per unit x is s = ln(9/8). The action change per unit x is 2g. The [lapse hypothesis](duration_source.md#a-calibration-that-could-fail-even-on-stationary-variations) assigns this an integrated rest energy derivative 2g/τ for a count of proper duration τ. Only the registered unit duration was run. This hypothesis uses the specified continuation of the Hamiltonian term and assumes no additional varying work or stress.

First, if a single ball contains this entire variation **uniformly** in volume V, C = Vℓ/5 gives the required ℓ/τ = 5s/(4πg) = **.05966958** in natural units. The literal radar identification gives 1.

Now instead allow arbitrary **nonnegative** distributions of this energy derivative along the shortest segment joining the two holders. Suppose each surveys a rest ball of radius ℓ with the other holder on its rim, in a common rest geometry. Use the same preparation, variation, regional nine-channel entropy and normalized distribution ν in both comparisons. The two centres give separate regional tests. These are additional hypotheses, including that the [ball modular kernel](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1128) applies to this possibly concentrated source.

Write ξ for distance along the segment divided by ℓ and L = ℓ/τ. Exact first-order matching requires both

    s = 2πg L ∫(1−ξ²) dν,
    s = 2πg L ∫(1−(1−ξ)²) dν.

The weights sum to 1+2ξ(1−ξ), between 1 and 3/2. Hence

    4s/(3·2πg) ≤ L ≤ 2s/(2πg),    or    .03182378 ≤ L ≤ .04773567.

Both limits are sharp for measures on the closed segment. The midpoint attains the lower one, equal endpoint weights the upper, and mixtures cover the interval. If only the interior is allowed the endpoints can be approached. At L = 1 the two absolute error allowances must sum to at least 2πg−2s, so one must reach **πg−s = 2.349618** nats per unit x. This bound concerns the kernel comparison. Replacing a localized distribution by smooth central stress in the small-ball expansion would need a further error bound.

The reciprocal timing rules out this literal identification even when the distribution is free within that class. It leaves open other speeds or clocks, contributions off the segment or of both signs, other regional records and other lapse responses. The [stationarity test](Balance.lean) would separately require η times the area slope to equal −s at fixed proper volume. Neither proper volume nor area, the calibration η, conserved spacetime stress or the ten tensor directions have been established. The action for reconstructed spacetime remains open.

## Replay

Release `20261203-electric-seams-v1`, Level 1 seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The receipt checks the preceding local duration calculation. Add `--mounted` to the first command to check the mounted release.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.reciprocal_radar"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_reciprocal_radar" "$p.test_local_duration" "$p.test_duration_source" "$p.test_volume_response" "$p.test_area_action"
~~~
