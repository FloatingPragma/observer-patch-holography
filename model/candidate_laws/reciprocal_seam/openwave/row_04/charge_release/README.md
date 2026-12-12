# Can a distant observer recover a phase after the charges return?

**[Can electric readings count a whole travelling quantum?](electric_count/README.md)** On fresh copies, 26 pairs and four consecutive appointments bound the exclusive match above 97.23% with a calibrated bridge. The count still exceeds 70.06% without that bridge.

**Yes, on a prepared source with a retained reference.** At three contacts the observers open both alternatives together, wait one local record, undo the openings and compare the signals for a blank return. On success every material address is back to its starting reading. After release there is no further drive. Observers 52 and 56 compare their electric readings with a reference kept at the source. Jointly the records violate a bound obeyed by every source that just measures the prepared input and sends a replacement, subject to the detector and isolation assumptions below.

[Source plan](DESIGN.md) · [Receiver after pilot](RECEIVER.md) · [Derivation](PROOF.md) · [Measurements](electric.json) · [Independent reader](listen.py) · [Verdict](verdict.json) · [Scalar bounds in Lean](Calibration.lean)

**[How many quanta does the receiver require?](coverage/README.md)** The same electric readings, together with the calibrated line sensitivities, force a probability above 19.24% for exactly one quantum in two specified modes on the successful phase-corrected opening. All other modes are unrestricted. A proposed additional collector would deliver a qubit with squared Bell overlap above 0.9452 on more than 16.58% of those releases. The original electric receiver did not implement that filter.

## Whose records?

This is a **simulated follow-up** on the complete Level 1 sphere, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the contacts 1–3, 10–11 and 25–66 at ranks 36, 32 and 8. We prepare fresh copies with compensating charges on 0, 2, 4, 5, 6, 7, 8, 9 and 12, and the transverse ground. We supply coherent total counting, relative phases, a reference qubit, the three inverse comparisons and their timing. Which charge moved must stay private even from a discarded path register.

Keep exactly one moved charge without disclosing which, probability 3/8. The reference distinguishes two superpositions of these three alternatives. On one bank use the measured stationary electric gradient to correct the phases at the inverse. Three blank returns then occur with probability 0.00195657 given the first selection, or **0.07337% of prepared triples** for this reference input. Include every success. No arrival selection is made. The launch calculation gives the following probabilities conditional on success.

| Launch | Exactly one quantum | Distant comparison W | W after deducting errors |
| --- | ---: | ---: | ---: |
| Correct the three phases | 0.992296 | +0.01421325 | ≥0.0136545 |
| Omit the correction | 0.809197 | +0.01152151 | ≥0.0109692 |
| Permanently record the position | 0.014697 | −0.00011210 | ≥−0.0006368 |
| Equal phases with no reference tag | 0.004388 | untested | untested |

For the corrected preparation the one-quantum probability is at least 0.99020 across all logical inputs conditional on their own successes. The calculated squared overlap with the entangled reference and two predicted travelling packets is 0.99134 at every available wait. At 150 it is 0.02029 against the initial shape and 0.03617 against reversed propagation. The [free rotation](../quantum_flight/PROOF.md) gives the all-wait inference. These model predictions use the source. A positive distant comparison by itself does not measure a quantum count or this overlap.

## What the receiver needs

52–56 is seven contacts from the closest launch address. Each matched copy supplies one squared electric reading after subtraction of the stationary background, compared with a sign on the retained reference. The 1,353 settings span 177 to 262,094 local records after release. These are distinct appointments with calibrated clock correspondence. The [reader](listen.py) isolates the nonzero difference frequencies of 26 lines, discards the unknown positive diagonal contribution and allows arbitrary occupations with finite second moments. A source that measures and prepares a replacement gives **W ≤ 0**, even with a success flag, in the absence of an entangled side channel. A static record cannot supply the observed differences. Leaving the sharp addresses readable instead of undoing them removes the remote phase.

The moment data are simulated expectations. The bound requires total error at most 10⁻⁶ in each subtracted, halved matrix in Frobenius norm, frequency calibration to 10⁻¹² radian per step, the same ensemble at every setting, trusted reference measurements and the stated chart and free law. No physical sampling budget has been demonstrated. Independent replay checked the active seam, the 92 alternatives disjoint from the source, the initial electric kick and the conversion probabilities. Recomputing the harmonic phases with extended precision gave residuals below 8 × 10⁻¹¹ against the 10⁻⁸ allowance.

## What travels?

An independently supplied field with the same joint reference statistics at release would pass. The surviving correlation belongs to the accessible radiative modes collectively. One seam on one copy cannot certify it. The source receipts identify a way to prepare the signal from three dressed charge alternatives. They supply no evidence of a freely travelling material stock, a rest energy, or an intrinsic clock rate. [OW-04](../../solutions/row_04.md) keeps its existing scope. The [two-setting calibration](../released_memory/ORDINARY.md#when-the-background-phase-is-unknown) also shows why a single blank rate cannot calibrate an unknown electrical reference for the interaction and clock tests.

## Replay

From the research repository with the sibling Collider, NumPy, SciPy and NetworkX, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.charge_release
python3 -B -m "$m.acquire"
python3 -B -m "$m.listen"
python3 -B -m unittest "$m.test_release"
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/charge_release/Calibration.lean)
~~~

Add `--offline` to acquisition to use the deposited geometry without checking the mounted manifest. The acquisition compares bytes on the producing numerical stack. The reader uses the recorded moments and calibration alone. The [tests](test_release.py) also compare independent recurrences and the known and unknown phase controls.
