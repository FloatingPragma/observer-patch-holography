# Can the same local calibration predict a current and two echoes?

**Yes. Observer 124 can infer the energy crossing from face 47 to 7 and recover the launch entropy slopes from three squares at a single stop.** Opposite source signs increase the current by a factor of 13.36. The two tagged diagonal echoes remain unchanged. An imposed change to the propagation coefficient at 7 reverses the same-sign current and moves just one diagonal amplitude. All four-count return bins stay fixed.

**2a · Observer measurements.** The measured current follows from the field action. [Two equal-energy trials](../row_19/equal_action.md) test which further identifications with stress could work.

[Readings](crossing_action.json) · [Replay](crossing_action.py) · [Independent checks](test_crossing_action.py) · [Source](flux_pair.md) · [Four clocks](../row_27/four_clocks.md)

These are simulated follow-ups on the Level 3 chart, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Use the inherited [free field, c2–c6](../../../reciprocal_seam/SPEC.md#declared-construction), matter held fixed, one continuing record per matched step. Each stop and setting uses fresh copies with no earlier read. Keep every outcome. Potentials q give electric differences Cq, p is raw flux, both in units scaled by √18. Fix the common central sector and subtract the blank.

## Local variation of the propagation action

For h = 1/3, face areas Aᵢ and kᵢⱼ links between i and j, put mᵢ = h/Aᵢ, dᵢⱼ = qⱼ−qᵢ. Primes advance one count. The free action in unit-action coordinates is

    I = Σₙ [Σᵢ (pᵢ′(qᵢ′−qᵢ) − mᵢ pᵢ′²/2) − h Σᵢ<ⱼ kᵢⱼ dᵢⱼ²/2].
    pᵢ′ = pᵢ + h Σⱼ kᵢⱼ dᵢⱼ,     qᵢ′ = qᵢ + mᵢ pᵢ′.

The negative explicit derivative with respect to ln mᵢ at one visit is mᵢ pᵢ′²/2. The current follows from an independent variation of this same action. Use arbitrary finitely supported coefficients tᵢ(n), with minus subscript denoting the previous count. Choose

    δqᵢ = −(tᵢ₋ pᵢ + tᵢ pᵢ′)/(2Aᵢ),
    δpᵢ′ = −Σⱼ kᵢⱼ (tᵢ+tⱼ)(dᵢⱼ+dᵢⱼ′)/4.

For constant t on a solution this is minus t times the centred time difference divided by h (for p at the primed count). On an arbitrary trial path the coefficients of δqᵢ and δpᵢ′ are respectively pᵢ−pᵢ′+hΣⱼ kᵢⱼ dᵢⱼ and qᵢ′−qᵢ−mᵢ pᵢ′. Collect the coefficient of each tᵢ to get

    δI = Σₙ,ᵢ tᵢ [eᵢ′−eᵢ−Σⱼ Jⱼ→ᵢ],
    eᵢ = pᵢ pᵢ′/(2Aᵢ) + Σⱼ kᵢⱼ dᵢⱼ²/4,
    Jⱼ→ᵢ = kᵢⱼ (dᵢⱼ′+dᵢⱼ)(mᵢ pᵢ′+mⱼ pⱼ′)/4.

Thus each balance holds on free solutions. Antisymmetry cancels internal crossings in every region. This uses the full coordinate equations with the common mode fixed afterwards. It recovers the equal sharing of [the earlier direction test](../row_27/front_current.md#check-by-an-energy-balance) for this particular variation. Use symmetric products in quantum expectations. On the displaced c5 mixtures the excess quadratic is exactly the average over the displacements, even when the excess mean field vanishes. A mirror can supply work and is absent in this balance.

## Measure the coefficients without the diagonal echoes

On separate copies launch ±.1 in potential. After one step difference the two means and divide by .2. The receiving face i and a blind neighbour start unshifted. The latter also has zero flux response at this count. Divide the signed electric difference qᵢ′−q_blind′ by the flux response pᵢ′ to obtain mᵢ.

| Launch face | Receiver, face | Blind face | Seam | Gain |
|---|---|---|---|---|
| 47 | 87, 7 | 41 | 129 | 1/21 |
| 7 | 104, 47 | 39 | 155 | 1/6 |
| 7 | 344, 41 | 39 | 124 | 1/3 |
| 47 | 368, 39 | 127 | 470 | 1/3 |

For a separate test use the four-clock unit mirror. Let X and Y be positive square roots of the first signed returns at count four for 47 via 41 and 39 via 7. The two-hop flux responses are reciprocal. Each path contributes h² times its intermediate gain and both link multiplicities. The intermediate lists with multiplicities are (39,40,40,7,7) and (41,40,40,47,47). Hence the unsurveyed gain of 40 cancels.

    X−Y = [m₃₉−m₄₁+2(m₇−m₄₇)]/9 = −5/189.

A static doubling of m₇ alone predicts −3/189. The replay gives both differences, unchanged on blank or either sign preparation. Each mirror setting is linear, so subtracting opposite launches cancels any common background. With 10⁻⁷ absolute error per raw mean the four gains err by less than .0000041 each and predicted minus observed root difference by less than .00002. These are resolution conditions.

## A directed transfer and an independent entropy prediction

At count zero put flux displacements (x,−x) on 40,41 and (y,−y) on 33,49 with an unread fair common sign. At both 7 and 47 the first-step potential shift is zero. At step two the new flux shifts are P = (x+y)/9 and Q = (2x−y)/9 respectively, by the measured incident multiplicities. Their link 170 between 118 and 124 has electric shift vQ−uP, with u=m₇ and v=m₄₇. Link 175 carries the same shift.

Observer 124 reads the two face fluxes and the signed seam on separate copies. Write r, s, z for the three excess mean squares. The two local drift derivatives are ur/2 and vs/2. Summing the directed crossing on both links from count one to two gives

    J₄₇→₇ = (v² s − u² r)/2.

This is a contribution to the regional balance. Other links also carry current. For x²=1 and y=±x the total added free energy is 2 in both cases. The two currents are .00011548 and .00154321. With y=2x the current is negative. Doubling u as a changed-action control gives −.00005249 for y=x, even though both flux powers stay fixed. The source signs and a change of propagation therefore separate on this apparatus.

The electric square gives ⟨PQ⟩ = (u²r+v²s−z)/(2uv). Invert x=3(P+Q), y=3(2P−Q) at the level of moments. The [independent vacuum modular coefficients](flux_pair.md#an-entropy-derivative-measured-by-three-squares) now predict the entropy derivative at **launch**, for five, eight and twelve faces. For y=x/2 with probability .8 and y=−x/2 otherwise the predictions are 3.36266, 4.26128 and 4.65777 nats per unit admixture. The changed drift control keeps that original launch reference. With exact gains and errors ≤10⁻⁷ per excess square the last two slopes err by less than .00025.

Including the gain errors above, the registered eight- and twelve-face predictions err by less than .0022 on all five settings. Indeed r,s < .112 and z < .0031 even with square errors. Over the gain intervals the partial derivatives of ⟨PQ⟩ in u,v have magnitudes below 9 and 2.5. The slopes multiply that cross moment by less than 40 in magnitude. The current errors including the changed-action control remain below 1.3 × 10⁻⁷. These tolerances hold with fixed source family, incidence, blank and modular calibration. No finite sample count is inferred.

Both drift derivatives and this current alone miss a real distinction. Fair signs times (x,y) = (2/3,1/3) or (0,1) give identical r and s, but their eight-face derivatives differ by more than .87. Even including z, the unique linear reading of the eight-face slope in (r,s,z) has coefficient −5.702 on s. The moment map is invertible and the allowed second moments span three dimensions. Thus positive weights on just these three action squares cannot explain that slope throughout the family. Other registers or stresses remain open.

This closes a finite conservation and readout test on the free action. It leaves the [G2 and G3 identification](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253) open. Neither the chart gains nor the tagged echo amplitudes are independently established proper lengths. A conserved discrete energy current need not be the Hilbert stress in a surveyed ball. No gravitational response, full spacetime action or calibrated gravitational constant follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.crossing_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_crossing_action"
~~~
