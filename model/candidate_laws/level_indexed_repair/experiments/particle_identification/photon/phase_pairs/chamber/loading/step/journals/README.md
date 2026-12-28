# Which phase comparison survives a detector triggered by a hit?

**Use four readings on the same receiver.** For a chosen pair let \(W_m\) be its mean work difference between the two [opposite phase settings](../README.md), per enrolled release, at shutter setting \(m\). Retain the misses. With the other mouth closed, measure

\[
 C_{ij}=W_{ij}-W_i-W_j+W_{\varnothing}.
\]

A trigger loading the measured positive standard whenever 160 records a hit would report **42.666617** on a pair, above the coherent source’s minimum of about 24.634. Yet this trigger gives **zero** for \(C_{ij}\). Those numbers combine existing calibrations. No flight was transduced into the chamber here.

## Why the four readings cancel for the archived flights

Compare the complete address-to-word maps in the [three-aperture archive](../../../../../three_apertures/books.json.gz), using the same rosters. Each includes all recorded payments up to the clock payment from 167. On every one of the twelve preparations, the eight shutter settings give either one journal or two. In nine preparations the journal is constant. In sectors 2, 3 and 4 with sense −1 it depends solely on A, B or C respectively. All eight no-launch blanks agree. The [reader](whole.py) checks exact equality before decoding the individual words.

For each of the 36 preparation and pair choices, the pair journal equals one single journal and the other single equals the closed journal. A fixed detector applied to the **whole journal of one trial** must respect both equalities. It can know the release setting and the pair being tested, use any nonlinearity, prepare any chamber load and give a signal on a miss. Equal journal inputs must have the same response at each fixed phase setting. Therefore \(C_{ij}=0\) for every pair, with any common weights over preparations. Randomized detectors give this result in expectation under the same conditional response. A nonlinear decision on a batch, a test of residual door positions, memory across trials or a separate report of the shutter mask adds information outside this implication.

The [Lean proof](Contrast.lean) uses the integer numerators of the recorded differences at a common gain. If each arm differs from such a reading by at most \(\epsilon\), the absolute four-arm difference is at most \(4\epsilon\). The same bound on means follows by averaging with common weights.

## Held experiment on a common source

For the [coherent input with at most two components](../../../../README.md), transfer the two mouths to the calibrated bins with relative phase preserved. Keep the same converter for each single and the pair. Each single by itself has zero cross-link work, as does the dark control. For the specified equal singles of 1/12, pair throughput of 1/6 and zero real overlaps, at least one pair must give \(|C_{ij}|\ge128/(3\sqrt3)\) per enrollment. Mimicking this by deviating from the journal-only prediction requires an error above **6.1584 chamber units** on at least one arm. Count uncertainty in throughput, detector drift and source preparation in addition to the calibrated slope errors.

A detector told which shutters were open could load the positive standard for single hits and the negative standard for pair hits. This gives a large four-arm difference with exactly the original arrival records. Keep the shutter assignment hidden from the detector, include independent one-route and dual-route controls, and verify transfer on the same exposures. A nonzero result would distinguish the tested record channel. Photon identity would still need the independent frequency and energy comparison.

Run `python3 -IBS whole.py` here. From the repository’s Lean directory run `lean ../model/candidate_laws/level_indexed_repair/experiments/particle_identification/photon/phase_pairs/chamber/loading/step/journals/Contrast.lean`.
