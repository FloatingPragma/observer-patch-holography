# A tagged signal across the entropy experiment

**The cap entropy changes. The transfer of a marked signal stays exactly the same under free propagation.** An external sender and two adjacent receivers can detect a change in the propagation rule on just the source seam. They can also see an apparent shift if they read an uncorrected intensity instead of the signal.

[Exact transfers](pilot.json) · [Replay](pilot.py) · [Independent check](test_pilot.py) · [Source preparations](../row_26/cap_mix.md) · [Earlier two-direction timing test](../../../reciprocal_seam/openwave/row_27/catalogue_link/geometry/six/optical/NOTE.md)

## What the observers compare

Use the complete registered Level 3 chart, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The preparations and readout are simulated on replicas. Start with the 84–87 comparison of [the four nested caps](../row_26/cap_mix.md), including the sharp +3 transverse displacement, a rare hidden displacement, centred Gaussian noise and the signed squeeze. Read each entropy on unprobed copies at preparation. On separate copies hold stocks and use the inherited free field step. No further exchange acts during flight.

* The station at owner 105 applies a signed potential impulse ±ε on face 48, raw flux unchanged. Set ε = .1 in unit-action field coordinates. This drives differences on the boundary and adds no divergence. The unchanged uniform potential convention is immaterial.
* The station at owner 346 reads raw flux on faces 126 and 128, which share seam 475. Each station counts continuing records from a supplied common launch mark, one field step per matched count. Take fresh terminal copies at counts 1 to 5. The stations need access to the specified face readings and the supplied synchronization. No conversion to proper duration or seconds is inferred.
* At each output i take Gᵢ = (mean₊ − mean₋)/(2ε) with equal background preparations. All attempts count. The three faces lie outside .35 radians in the specified spectral chart, the closest with margin .0000478 radians. These are selected ports. The graph was inspected to find a short route through seam 123 and a comparison route beside it. The angular labels are descriptive. The coefficient test uses the actual enrolled connections.

## Why the tag is independent of the background

Write A for the face areas, C for signed incidence and L=CᵀC. The free field advances raw flux and potential differences by

    p′ = p − Lq/3,       q′ = q + A⁻¹p′/3.

A displacement before this linear step is a displacement after it, advanced by the same matrix. Thus the full joint distribution of the two measured fluxes shifts by ±εG at every count. This is an operator identity for a field displacement, valid also for correlated and non-Gaussian backgrounds. For any linear output the difference of means isolates its transfer. All centred moments of a given background are unchanged by the pilot. Background noise can vary between preparations. An instrument with fixed gates on the absolute readings need not have constant acceptance.

At face 128 the sharp background alone contributes .026189 at count two while the pilot response is still zero. For a squared reading the difference divided by 4ε is the background mean times G. On this face at count four it exceeds .000245 for the sharp launch and is zero on the centred launches. Such a change needs no change of travel time or direction.

## A response that can fail

Change just the weight w of the spring on seam 123 between faces 40 and 41, using L = Cᵀ diag(weights) C. The unchanged value is one. The controls w=0 and ½ are supplied changes of propagation. Keep the chart, pilot, raw readers and launch mark fixed.

Both channels first respond at four counts. At that first count each shortest path contributes its spring product divided by (3⁷ × the product of its three intermediate areas). Each hop uses one flux update, with three intervening potential updates. Summing paths, or iterating with exact areas in sixths, gives

    G₁₂₆(4) = 17/8748,     G₁₂₈(4)/G₁₂₆(4) = (120+28w)/119.

Calibrate a directional difference D = G₁₂₈ − (120/119)G₁₂₆ on the disabled spring at count four. The comparison at five uses the same coefficient. The direct matrix replay also checks reverse propagation by launching at each receiver.

| Spring weight | D at four | D at five | First resolved sign |
|---:|---:|---:|---|
| 1 | 1/2187 | .002281 | positive at four |
| ½ | 1/4374 | .00113455 | positive at four |
| 0 | 0 | −.00006258 | negative at five |

An absolute error below 10⁻⁶ per raw mean at calibrated ε gives error below .0000201 on D. A threshold |D| > .00003 separates the indicated counts and signs. This is a required resolution. The fourth-count null comes from cancellation. The individual channels still arrive at four on the disabled control. The readout measures a two-port pattern, with no independent calibration to a bending angle.

The [earlier powered assembly](../../../reciprocal_seam/openwave/row_27/catalogue_link/geometry/six/optical/NOTE.md) also isolates propagation using opposite signals. Here the flight and the signed entropy derivative use the **same** cap chart and preparations. A geometry rule predicting a change of this transfer purely from that derivative while retaining the same free field, stations and calibration would fail. A source-dependent reconstruction of the proper clocks, bearings or evolution would require its own comparison. This is no exclusion of gravitational delay or bending on the effective spacetime.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.pilot"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pilot"
~~~
