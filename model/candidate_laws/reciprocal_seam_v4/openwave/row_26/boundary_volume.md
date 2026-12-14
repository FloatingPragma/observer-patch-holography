# Can the first message between the two ends set area and volume?

**Two preparations give exactly the same first channel in both directions, yet require different area responses if volume is fixed.** Waiting two more counts at the same receiver distinguishes them. The comparison also gives a numerical test for any *independent* volume survey.

[Receiver records](boundary_volume.json) · [Calculation](boundary_volume.py) · [Checks](test_boundary_volume.py) · [Regional entropy](regional.md) · [Physical hypotheses G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253-L287)

## 2a · What the receivers agree on

Use the Level 4 [five-holder experiment](shared_relays.md) on 291–290–481–483–480. The receipt pins the source manifest and the regional preparations. R is the reference, U the uniform comparison and M the matched blend preserving the total exchange score to the deposited precision. Each trial starts on a fresh copy. No mixture label accompanies a message.

Use the [first-reply intervention](first_replies.md). Replace the sender by an independently chosen colour ray just before its contact. Leave every other visit live. One continuing local record per link brings the first possible dependence on that choice. Retain all answers. Alignment, replacement, terminal analysers and these preparations are supplied.

For each ordered pair the entire one-receiver channel is

    E(X) = c X + (1−c) tr(X) I/3.

The environment left after discarding the sender is invariant under common colour rotations and the exchanges commute with them. Thus the output for a pure ray is scalar on its orthogonal plane, the same after rotation to any ray. Linearity gives the formula. Measuring one match probability T fixes c = (3T−1)/2. The tests check a different complex ray, including off-diagonal output entries, on all twenty paths. Earlier receivers see I/3.

Calibrate the mixture fraction α from **only** the first 291→480 readings, using c on that path.

    α = (c_M−c_R)/(c_U−c_R) = .125057602…
    L = (1−α) R + α U.

Thus M and L have the same channel by construction. The reverse channel agrees too. After the first matching A the unperturbed launch is its mirror image. Indeed the [common-plane average](overlap_reference.md) commutes with every permutation, R and the second harmonic use functions of the sweep, and U uses a permutation average. Reflection J after A squares to the sweep, so JA preserves these preparations. Reflection also exchanges the two matchings. This predicts equality on the return direction launched one count later.

The table uses a held ray proportional to (1,i,−1). Each column is a separate trial. The last two settings test whether these preparations are distinguishable at all.

| Launch | 480→291 at four | 481→291 at two | 291→480 at six |
|---|---:|---:|---:|
| R | .338229 | .472636 | .541754 |
| U | .369391 | .493590 | .586288 |
| M | .342126 | .469203 | .538914 |
| L | .342126 | .475256 | .547323 |

## 2b · A necessary volume response

For the largest [regional register](regional.md) let H denote its conditional nine-channel entropy, averaged over its declared settings including skips. From its own outcome frequencies at R the slopes toward U and M are hᵤ = .04610502 and hₘ = .00123234 nats per unit mixture. Therefore

    dH[M−L] = hₘ−α hᵤ = −.00453345 nats.

The direction preserves both first channels. The tests check that R ± .1(M−L) are stationary positive preparations on the same common support, numerically. A two-sided variation is also available for sufficiently small steps since R is faithful there. This comparison assumes such stationary variations are admitted.

If proper volume and area both depend only on these bidirectional first channels, both stay fixed along this line, **for any conversion functions**. This contradicts G4 stationarity dH + η dA = 0. A volume survey seeing other records can evade the contradiction.

More specifically assume that ηA uses a differentiable nondecreasing calibration of the two first channels' ability to communicate. Write g ≥ 0 for its slope toward U. Its slope toward M must be αg. Let vᵤ and vₘ denote the slopes of a separate proper-volume reading. If every tangent in the kernel of that one differential is allowed at fixed volume, then dH + η dA must be proportional to dV on this two-dimensional plane. As hᵤ + g > 0, this requires vᵤ ≠ 0 and

    vₘ/vᵤ = (hₘ + αg)/(hᵤ + g),      hₘ/hᵤ ≤ vₘ/vᵤ < α.

The lower endpoint is .02672894. A survey identifying the matched total with fixed volume fails this test. With absolute errors ≤10⁻⁵ per match and per odd rate, exact reference slope and weights, each contrast of c costs ≤.00003 and each entropy slope costs ≤.0000111. Even allowing these errors the necessary ratio lies between .0264 and .1259. An unresolved equality in a noisy experiment alone would not establish the exact channel degeneracy.

## Which capacities have the wrong sign?

On the variation toward U all eight directed one-link gains stay at 1/2. Every longer first gain increases by more than .031. Any earlier channel can be reproduced from the improved one by replacing the output by I/3 with probability one minus the gain ratio. Hence no communication capacity monotone under receiver processing can decrease on this family of independent uses. For example, sending basis labels and reading the same basis gives a symmetric channel. Its classical capacity in nats is

    [(1+2c) ln(1+2c) + 2(1−c) ln(1−c)]/3.

Between the ends it rises from .00005379 to .00287668. All three regional entropy slopes are positive. A nondecreasing area assigned from these capacities has the wrong sign if this variation preserves the corresponding volumes.

Unassisted quantum transmission gives zero throughout. For c ≤ 1/4, measure in one of [four bases](../consensus/volume_response.md) chosen uniformly and prepare the result. This realizes c = 1/4, checked on all matrix units. Additional replacement gives each longer channel. At c = 1/2 route the input to one of two receivers at random and give the other I/3. This extension produces the same marginal channel at both. Any unassisted encoder over independent uses would thus allow two separate decoders. Their entanglement fidelities with a common d-dimensional reference sum to at most 1+1/d. The two maximally entangled projectors tensored with the unused identity have range overlap norm 1/d by contracting their common index. Both fidelities cannot approach one.

The argument concerns separate first messages without correlated side information. It leaves open later same-pair readings, joint receivers, and an area reconstructed from independent geometric records. The comparisons establish neither a proper volume nor an attraction.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.boundary_volume"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_boundary_volume"
~~~
