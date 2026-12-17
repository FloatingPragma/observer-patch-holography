# Which electric reading predicts the return?

**2a · Observer measurements.** P and K see an electric wave arrive during the first three visits of the [same four-site release](seam_star.md). Its effect on the return depends on the electric shift on the returning arm. Two launches with identical shifts on the shared contact PK produce measurably different returns.

**2b · Consensus.** The five electric differences predict the sign of the change of the centre along the arm before anyone reads the final location. The inference uses the registered material frame and the local clocks previously compared at those sites. The propagation coefficients are fixed throughout. This tests electric action on motion. A change of gravitational range remains open.

[Paper, page 361](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=361) · [Counts](seam_cross_signs.json) · [Reader](seam_cross.py) · [Results](seam_cross.json) · [Independent evolution](test_seam_cross.py) · [Earlier pilot test](beam_seam.md)

## Same release, four controlled interventions

Release **20261203-electric-seams-v1**, run **level202-r3000**, seed 2026120202, manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The [seven-ring registration](seam_star_source.json) and [longer chart](outer_chart.json) supply contacts and face counts. The [registered priorities](seam_star_source.py) agree across each contact. These signs are simulated follow-ups with seed 20261216826 under the proposed joint split. A repeated preparation and matching schedule are supplied.

Use P (1549354128) and K (1549486176). Before delivery, the positive books a combination of the three [closed tours made from the ten circuits](beam_seam.md). Negative integers reverse the orientation. Each completed tour restores the location. Then take the same route to P and enable the arms 2, 1, 3, 2. The marked position is read only on stopped copies. The clocks independently identify stops three and four using their passive phase intervals, with the fourth pairing supplied.

The three pilot shifts vanish on **every** incident arm at the first three entrances. Multiplication on the registered incidence gives the following changes at the third exit, in units of \(1/8748\). P measures all three differences. K checks the opposite of the last difference at its own end.

| Launch | Pilot coefficients | Other arm | Returning arm | PK | Frequency at 1549354208 after visit four |
|---|---|---:|---:|---:|---:|
| 0 | 0, 0, 0 | 0 | 0 | 0 | .311407060 |
| 1 | 1, 0, 0 | −4 | 20 | −16 | .311400347 |
| 2 | 2, −3, 2 | −16 | 0 | 16 | .311407078 |
| 3 | 3, −3, 2 | −20 | 20 | 0 | .311400400 |

## The finite implication

The [three-step result](BeamSeam.lean) applies at the protected entrances. At the fourth entrance the alternatives differ by the free displacement of the field. Only arm two is active. The other electric shifts commute with its exchange, and their phases disappear in the terminal location probabilities. The magnetic shear also preserves these probabilities. In the two exchanging alternatives the shift e on arm two changes their relative price by \(-e/54\). Two launches with matching e therefore have identical fourth location probabilities for arbitrary common input. A mismatch \(\delta\) changes the relative generator by at most \(|\delta|/54\). Integrating the difference between the two unitary evolutions bounds it by the same amount. Taking both terms of the probability difference gives the conservative bound \(|\delta|/27\).

The two matched pairs are (0,2) and (1,3). The measured shifts, with error on both signs, bound the possible change of each true probability by \(1.22\,10^{-8}\). The largest observed difference is \(5.75\,10^{-8}\), within the additional \(5\,10^{-7}\) sampling allowance. These pairs vary both inactive arms. Neither comparison alone tests whether changing an active arm matters.

**The decisive pair is (0,3).** The PK shift is identical. At the fourth visit compare active with held on fresh copies of each launch. [Five first differences](seam_star_one.py) and the earlier pilots imply that the change at 1549354208 is between −11.67 and −1.87 parts per million. No final location enters that interval. The reserved counts give **−7.16 to −6.15 parts per million**. The third occupations agree because the earlier entrances were protected. Thus the interval also describes the change of signed transfer, or of the mean displacement component in equal arm units. Only this arm exchanges during the fourth visit.

## Checks and limits

The reader orders both appointments, applies the earlier calibration to the five first differences on each launch, checks the two matched pairs and resolves the sign before opening any locations. The earlier transfers through three visits predict the initial positions of all four controls. Including the new transfers gives 32 predictions within \(2.15\,10^{-7}\) of the measured frequencies. These include the locations used for the matched pairs. Reversing one clock pair or swapping the live and held signs at P fails its check.

The [instrument](seam_star.md#instrument-and-independent-calculation) uses \(2^{65}\) simulated trials per electric mean and \(2^{48}\) per location or bridge setting. On these 56 electric means the largest free bias is below 2.505. The same Gaussian bound with this bias still permits \(1.5\,10^{-7}\) per mean. The three earlier shifts agree within \(5.11\,10^{-8}\) across all settings and both homes. The generator applies the booked tours and propagates their displacements through the entire field calculation. A [second implementation](seam_star_check.py) adds each oriented tour to the initial electric columns on the smaller registration and evolves the four visits in the oscillator basis. It checks all 56 means within \(3.65\,10^{-8}\) and all 32 location frequencies within \(4.37\,10^{-8}\).

The pilots change the incoming field on a fixed incidence graph. Inferring a change in propagation caused by the measured release would require an additional implication connecting that release to physical range or clock comparisons. The response here can already be explained at fixed geometry.
