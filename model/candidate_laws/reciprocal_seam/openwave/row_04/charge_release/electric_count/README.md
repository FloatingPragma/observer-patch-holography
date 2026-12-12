# Can electric listeners count one travelling excitation?

**[Can the listeners guess one hidden sign?](single/README.md)** On each successful release, 26 pairs share one electric reading each. A reference owner names a direction and withholds the sign until they guess. The detector is the same for every direction. At waits 150 and 1,024 the specified source predicts over 73.16% correct for every direction. Even the earlier count alone gives over 57.4% with the calibrated detector. The reference bias alone gives at most 53.13%. Recording the launch position brings the predicted score below 50.26% at 150. Only 0.07337% of preparations pass both checks.

**Yes on a successful release.** On a complete Level 1 sphere, 26 pairs of observers compare electric readings with a reference kept at the source. Their records put more than **97.23%** of successful preparations in the specified travelling one-quantum signal entangled with that reference, with all other radiative modes empty. Without the separate phase calibration the lower bound still exceeds **70.06%**. A device that reads the input and sends a replacement can reach at most 50% without another entangled channel.

[Design and pilot disclosure](DESIGN.md) · [Measurements](readings.json) · [Estimator](count.py) · [Bounds](result.json) · [Proof](PROOF.md) · [Scalar steps in Lean](Count.lean) · [Price comparison](price-check.json)

## What the observers keep

These are **simulated expectations** on the archived geometry of release `20261203-electric-seams-v1`, seed 2026120113, Level 1 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [three source pairs](../README.md) are 1–3, 10–11 and 25–66. Accept one moved charge without recording which. Correct the phases, undo the openings after one record and count every triple that returns blank. All original charge readings are then restored. Only **0.07337% of prepared triples** pass both selections. The detector makes no further selection.

On fresh matched copies, each receiving pair reports a signed electric reading above its stationary background. Each of the 26 pairs has its own two addresses. No pair touches a launch address. At each wait the pairs multiply their readings on the same copy, then compare each product with a sign on the retained reference. Collect these averages at four consecutive waits, counting from release on the participating observers' continuing records. Each group of four estimates the match at its **first** wait independently. The comparisons require clock correspondence under [c3 and c6](../../../../SPEC.md#declared-construction). No single copy gives a trajectory.

| First wait | Travelling match, lower bound | Without phase calibration | Fixed shape, upper bound | Reversed, upper bound |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.972346 | 0.700719 | same prediction | same prediction |
| 150 | 0.972343 | 0.700678 | 0.020652 | 0.037007 |
| 1,024 | 0.972343 | 0.700682 | 0.112432 | 0.016692 |

The match is a squared overlap with one specified joint signal. At 150, keeping a copy of the launch position limits the forward match to **0.005430**. Omitting the phase correction gives **0.786355 to 0.810673**. Changing the action unit from 18 to 27 in the simulator changes the inferred step per action from 0.01851852 to 0.01234568. The launch calculation independently predicts a match of 0.991341 in the registered case. Under the free rotation, applying the same unitary to the packet and the prediction preserves their overlap [between measurements](../../quantum_flight/PROOF.md).

## One calibration, two experiments

The observers first test each link with a known transfer and read the next two electric changes. The detector uses these changes to predict the travelling patterns. It needs neither the chart entries nor the declared action value nor a prior count of empty modes. The phase comparison at 12–16 assumes the local phase convention also holds on that bridge. A common positive bracket scale, the registered finite free dynamics, calibrated clocks, coherent preparation, an isolated reference and tight error limits remain supplied. The generator uses the declared ground. The inference from readings allows arbitrary finite second moments. No physical sampling accuracy is claimed.

On separate copies, also read 52–56 once after each listener pulse. With no fit to prices, the same response predicts the [OW-23 visitor comparisons](../../../row_23/price_spectrum/README.md) for all three sources, both charges and **171 appointments** through record 1,103. The largest normalized discrepancy is below 2.1 × 10⁻¹². One record late, each instrument misses by over 0.06 somewhere. This retrospective check uses the registered price convention. It gives no intrinsic onset of running coupling.

## Can a material tag be hiding here?

A receiver can sum all outgoing electric readings on a closed cut. Each source transfer and inverse cancel exactly on every successful copy. Every subsequent free change is in the image of the oriented face boundary C. With D the divergence, DC = 0. Hence **every cut** continues to report the original charge, even for the strong moving signal above. The same cut through the starting address reports a change of three on an independent sharp moved branch before the inverse. A new travelling net charge across any cut would fail this test. Compensated neutral substructure and another field preparation with identical joint readings remain indistinguishable. The bound counts radiation only. [OW-04](../../../solutions/row_04.md) retains its prepared scope.

## Replay

With the sibling Collider, NumPy, SciPy, SymPy and NetworkX, from the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.charge_release.electric_count
python3 -B -m "$m.measure"
python3 -B -m "$m.count"
python3 -B -m "$m.prices"
python3 -B -m unittest "$m.test_count"
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/charge_release/electric_count/Count.lean)
~~~

Acquisition checks the mounted manifest. Add `--offline` for the saved inputs. The acquisition byte comparison uses the producing numerical stack. The estimator only needs the deposited readings. The price replay additionally reads the other experiment's deposited record.
