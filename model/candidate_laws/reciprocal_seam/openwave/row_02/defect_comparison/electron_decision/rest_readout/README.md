# Weighing the original travelling charge without an electron energy anchor

Level 202 footprint 4293383343 formed on the facing material mouths of observers 1431127786 and 1431127797. An upper reading at the original partner selects the lower charge at the source with probability one half. The experiments below ask what a receiver can infer about its rest energy. The mass estimators use no Standard Model mass, and the original charge undergoes undriven flight during each declared free interval. The guided and all-contact exposures are commissioned measurements on this registered wiring. [Original formation and detector](../identity.json)

## Four moving lines determine a mass and test it

One does not need to stop the excitation, know its absolute phase, or fix a light speed in advance. Suppose the measured translation characters label momenta proportional to the signed mode numbers, and free energy and momentum obey one relativistic mass shell. Write $E_i$ for the unknown absolute energy of one moving component, $d_j=E_j-E_i$ for a frequency difference, and $s$ for the common squared conversion from mode number to energy units. Then

$$
2E_i d_j+d_j^2=s(j^2-i^2), \qquad R^2=E_i^2-si^2 .
$$

Two observed differences determine $E_i$ and $s$ when the two equations are independent. They give a candidate rest energy $R$ under the stated shell hypothesis. A third difference, from a withheld moving line, tests that inference. The frequency differences also eliminate any common shift in the assigned energies. The translation character is an observer measurement on the guide. Its identification with mechanical momentum in three-dimensional spacetime is an additional premise. [Mass-shell identity](../../../../../../../../Lean/Geometry/MassShellKinematics.lean) · [Finite difference and four-line obstruction](FourMovingLines.lean)

The registered 24-port circuit passes through the original formation and six native observers. We released a partner-heralded point charge directly from its forming mouth. A separate arm released the untouched strict pair. Neither launch was reshaped into a selected travelling mode. The terminal reader combines amplitudes from the guide using surveyed adjacent port splitters and phases and reads them at observer 1431127805, port 8. Separate translation registers resolve signed modes 2, 4, 6 and 8. Independent interference banks at exposures 0, 1, 8 and 64 resolve their frequency differences on the declared instrument bandwidth. Every bank retains the birth, admission and click counts. A separately supplied relativistic reference used the same geometry, readouts and inverse. [Detector circuits and inference](four_lines.py) · [Full records](four-lines.json)

| Launch | First three lines' inferred rest energy | Predicted fourth difference, joint 99% interval | Measured fourth difference, joint 99% interval |
| --- | ---: | ---: | ---: |
| Original lower after partner herald | 1.643 | 1.43205–1.44447 | 1.36550–1.36649 |
| Untouched strict forming pair | 1.650 | 1.42928–1.44818 | 1.36536–1.36676 |
| Relativistic reference, hidden rest energy 1.700 | 1.702 | 1.29366–1.30656 | 1.29941–1.30039 |

The declared exchange generator gives equally spaced frequencies for modes 4, 6 and 8. Modes 2 and 4 have a different spacing despite the same increment in translation number. The Lean calculation proves there is no common mass square, momentum scale and additive energy zero for these four guide readings. The fitted 1.643 therefore fails as a rest energy of this travelling branch. [Machine-checked test](FourMovingLines.lean)

## Weigh the charge while it spreads on the full chart

After four free exposures on all 1,437 seams, apply equal and opposite calibrated phase gradients to matched preparations of the original travelling lower charge. Measure the mean work relative to idle. Along one surveyed tangent direction the observer found **−0.003883 [−0.005893, −0.001873]** native energy units. In the perpendicular direction the observer found **+0.052259 [0.050249, 0.054269]**. These are simultaneous 99% intervals. The point-charge launch at zero exposure and the uniform same-charge preparation were independent controls. Convexity of a positive relativistic free-energy shell implies nonnegative mean work under equal and opposite additive mechanical impulses for every rest mass and every incoming momentum distribution. The negative reading rejects identifying these native phase kicks and work measurements together with that mechanical pair on this preparation. [Recoil records](recoil.json) · [Finite recoil implication](OpposedRecoil.lean)

A second experiment split a received stock into two coherent guide packets. They have identical port-position distributions throughout their free evolution. Fresh position records set the reunion exposure at 62.8667. The interference comparison found a relative phase of **2.0701 [2.0650, 2.0752] radians**. Equal position distributions do not supply individual worldlines or unequal proper times. A common energy per stock cancels from this fringe, and the guide frequencies predict the observed phase. [Reunion and controls](clock.json)

## A reading that survives the controls

The original point-launched lower charge has spectral weight 1/552 in the spatially uniform mode on the 552-port chart. Relative to a matched all-upper preparation, the exchange generator predicts **zero** excitation energy on this mode. A calibrated weak pulse supplied a coherent upper/lower reference. Separate matched releases read the third port, then collected the uniform amplitude with the terminal analyzer. The uniform-line estimate was **+0.00253 [−0.03198, +0.03704]** native angular-frequency units on the declared frequency branch. A lower-only offset of +0.30 was recovered as **+0.29626 [0.26223, 0.33029]**. The measured zero concerns the extended exchange mode relative to an occupied neutral background. [Observer counts and sensitivity control](source.json) · [Uniform mode proof](ConstituentCalibration.lean)

## Can an ordinary material donor calibrate the energy against vacancy?

All 102 nonzero outcomes of the 49 registered two-stock writes conserve weak-constituent count. Even granting the vacuum zero and every energy splitting within the weak and colour codes, the additive work comparison has rank five on seven stock energies. Adding a constant for each weak constituent changes the assigned rest energy of the lower stock while preserving all these work comparisons. A separately calibrated energy difference between a neutral weak upper and vacancy raises the rank to six, fixing the weak energies while leaving a colour-sector offset. [Rank audit](source.py) · [Exact calibration implication](ConstituentCalibration.lean)

We tried to make this reference from the actual donor and chamber ports on the received charge's custody route. A native splitter placed a neutral upper on one side or the other. The receiver recombined the two alternatives after a measured dwell. Two work assignments giving the upper constituent absolute energies of **1** and **2** yielded identical click laws. A +0.30 target detuning changed the clicks. The donor loses one weak constituent exactly when the target gains one, so the comparison measures the site-energy difference. Establishing a weak–vacancy total-energy calibration requires an independently accounted source for the change in weak count. Even that calibration of an additive material ledger requires a same-excitation spacetime implication to identify a continuum rest energy. [Donor experiment](donor.py) · [Click records](donor.json)

The original negative charge is confirmed. The measured free-guide frequencies and opposed recoil work reject the specified mechanical identification. An independent continuum rest energy and the physical electron identity remain open.

## Reproduce

From the research checkout with the sibling collider data available, the commands below verify the stored acquisitions and finite implications.

```sh
study=model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/electron_decision/rest_readout
.venv/bin/python "$study/four_lines.py"
.venv/bin/python "$study/recoil.py"
.venv/bin/python "$study/clock.py"
.venv/bin/python "$study/source.py"
.venv/bin/python "$study/donor.py"
(cd Lean && lake env lean "../$study/FourMovingLines.lean")
(cd Lean && lake env lean "../$study/OpposedRecoil.lean")
(cd Lean && lake env lean "../$study/ConstituentCalibration.lean")
```
