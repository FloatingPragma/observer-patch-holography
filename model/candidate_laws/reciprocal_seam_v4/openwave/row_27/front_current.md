# Which way did the echo enter?

**At observer 346 the original mirror gives 30° on both the three-port detector and the six local currents of the tagged response. With the same equal split of spring energy, two other mirrors give identical readings on all three ports at first reception but different current directions.** Observer 368 distinguishes those mirrors by the order of two arrivals on its own clock.

[First experiment](triangle_echo.md) · [Exact records](front_current.json) · [Calculation](front_current.py) · [Full field and balance tests](test_front_current.py) · [Sky comparison](echo_sky.md)

## A detector with six inputs

Repeat the Level 3 follow-up, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Hold matter fixed. At 346 launch ±.1 in potential on face 127. Compare a local mirror adding gain times its own raw flux to its potential after each step against the disabled mirror. For each raw face flux or electric seam reading take (on₊ − on₋ − off₊ + off₋)/.2. Use fresh terminal copies, include all outcomes and use one continuing record per field step. This measures the signed response to a unit launch.

Calibrate first with unit potential impulses and one-step flux readings on separate copies. Face 127 couples equally to exactly six neighbours. They couple around one cycle with the same strength 1/3 in this order:

    39 — 41 — 128 — 126 — 138 — 113 — back to 39.

Represent these equal successive steps as turns of 60°, with 39 at zero and 41 positive. This is a local angular convention fixed by the cyclic symmetry of the seven-port calibration. It requires no global mode directions. The record lists the endpoints of each incident seam and its sign for reading the potential difference from 127 out to the neighbour.

Take **all** single mirror faces two steps from 127 that stay at least two steps from each of 126 and 128. The one-step contacts select exactly five. Place the mirror on one face at a time. At 344 compare 39 and 41 to 127. At 368 compare 39 and 113 to 127. Each reports which responses appeared **before** its own first 127 response. Each can do this without a shared clock zero or the mirror's turn time.

| Mirror at owner, face | Earlier faces | First fluxes at 346 ×729 in order 126,127,128 | Electric angle | Incoming energy angle |
|---|---|---|---:|---:|
| 87, 7 | 41 | 0,1,2 | 90° | 60° |
| 84, 40 | 39,41 | 0,4,2 | 30° | 30° |
| 105, 45 | 39,113 | 0,1,0 | 0° | −30° |
| 104, 47 | 39 | 0,1,0 | 0° | 0° |
| 325, 115 | 113 | ¼,1,0 | −13.90° | −60° |

The mirror gain is one except for ¼ on 45, chosen to match the first response on 47. The enabled mirrors first respond to the launch after two counts. Flux appears on the earlier faces at three and on 127 at four. For any nonzero first mirror output, only its immediate neighbours can respond one step later. Precisely the listed neighbours have a single link each to that mirror. Their equal areas and couplings give equal first amplitudes, independent of the common gain. Thus the two order reports identify the direction in all five cases. Delaying the first nonzero mirror action shifts both arrivals equally. Suppressing the count-two action in the replay moves the 127 response to five and preserves each order report. This assumes a localized output and resolved first signals.

## Check by an energy balance

Use the [free field step](../../../reciprocal_seam/SPEC.md#declared-construction) on the **coherent response** extracted above. With h=1/3 and symmetric spring weights kᵢⱼ counting the links, put

    pᵢ′ = pᵢ + h Σⱼ kᵢⱼ(qⱼ − qᵢ),      qᵢ′ = qᵢ + h pᵢ′/Aᵢ.
    eᵢ = pᵢ pᵢ′/(2Aᵢ) + Σⱼ kᵢⱼ(qⱼ − qᵢ)²/4.

This splits each spring equally between its two endpoints. The sum is half the conserved field quadratic in the chosen units. Each term eᵢ is nonnegative by completing the square in pᵢ, using (Σ kᵢⱼ Δq)² ≤ 6Aᵢ Σ kᵢⱼ Δq². This local allocation is specified. The total alone does not select it.

Subtract consecutive readings and use the two updates. The change in eᵢ equals the sum of antisymmetric incoming currents

    Jⱼ→ᵢ = h kᵢⱼ [(qⱼ′−qᵢ′)+(qⱼ−qᵢ)] [pᵢ′/Aᵢ+pⱼ′/Aⱼ] / 4.

For the step **onto the ring**, 127 and its neighbours start with zero echo. The mirror is outside the ring. The centre stays at zero on that step, and each spoke measures xⱼ = qⱼ′−q₁₂₇′ = h pⱼ′/Aⱼ. Consequently the six incoming currents at 127 are exactly **xⱼ²/4**. Point back toward the senders by adding the six direction vectors weighted by these currents. This checks the timing prediction on separate copies using electric readings. The comparison measures the quadratic of the tagged mean signal. Subtracting total energies of the two physical runs would include interference with the outgoing field and possible work at the mirror.

For the held face 40, spokes 39 and 41 give 2/243 each. Each contributes 1/59049. The result bisects their directions. In the changed-propagation control, halve the 40–41 spring only. The ring links remain unchanged, though the self response on 41 changes. The earlier faces remain the same, but their incident amplitudes now have ratio 2:1, hence the energy ratio is 4:1. The three-port reading gives 19.107° and the six-spoke current gives **10.893°**. Order alone no longer fixes the weights.

Absolute error 10⁻⁷ per raw mean gives δ = 2×10⁻⁶ per contrast. The .00005 threshold resolves the listed arrivals. Before division by four the vector error is bounded by 2δ Σ|xⱼ| + 6δ², giving a six-spoke current angle error below .0023 radians for the table and the half-spring control. These are resolution requirements. The replay checks both relative signs of the [source pulses](../row_26/flux_pair.md). They leave the tagged response unchanged.

The electric angle measures a pattern in the aperture. It cannot by itself identify the incoming energy direction or establish an independent polarization degree of freedom. This experiment resolves the direction of local field transfer on the specified chart. It supplies neither a surveyed radial direction nor a proper travel time or a gravitational bend.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.front_current"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_front_current"
~~~
