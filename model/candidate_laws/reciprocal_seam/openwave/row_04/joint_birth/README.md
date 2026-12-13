# Do the birth pair and outside observers still share a quantum signal?

**Yes, on the complete Level 1 construction, after a single ordinary opening.** Owners 1 and 3 compare where the charge went or whether their opening can be undone. Other pairs compare electric readings. Shuffling which trial belongs together leaves both sides' individual reports unchanged. It destroys a joint signal that no mixture of separate preparations can supply on the calibrated detector.

**[Two appointments close the sensitivity gap](paired/README.md).** Repeat the full array test on matched copies one record apart. Under the same calibration at least one lower bound exceeds 0.00060, however late the comparison. This uses four consecutive outside appointments across separate copies.

The charge stays at its original pair. The observers need to compare their records to see the signal. The result establishes a persistent correlation between a dressed material address and a field, with no extra launch filter or retained external qubit. Radiation emitted by stationary matter accounts for this result. No material flight follows.

[Derivation](PROOF.md) · [Distant measurements](readings.json) · [Distant test](comparison.json) · [Array measurements](array.json) · [Array test](outside.json) · [Finite mixture inequality](Bound.lean)

## What the observers see

These are simulated follow-ups, release `20261203-electric-seams-v1`, Level 1 seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive fixes the chart and contact. Reproduce the strict opening on fresh copies with the specified charge balance and transverse ground. Keep both collar outcomes. Compare appointments on the participating observers' continuing clocks from that opening. Each sign setting uses fresh copies.

A positive lower bound rules out separate preparations under the stated calibration. The two tests have different normalizations. A negative result is inconclusive.

| Central appointment | Distant station and two faces, lower bound | 26 disjoint pairs, lower bound |
| ---: | ---: | ---: |
| 1 | −0.001196 | 0.002440 |
| 7 | −0.000491 | 0.012797 |
| 8 | 0.000227 | 0.011734 |
| 17 | 0.005842 | 0.010322 |
| 150 | −0.000868 | 0.013764 |
| 1,024 | 0.000752 | 0.012033 |
| 262,144 | 0.000958 | 0.009418 |

* The 54–55 station, ten contacts away, and its neighbours use 15 seams whose endpoints are all at least eight contacts away. They pass 11 of 21 comparisons. The first pass at eight dates this detector's sensitivity. It cannot date the first influence of the opening. Copying which end took the charge leaves every field-only report unchanged. Shuffling also preserves the separate terminal fringes. Both controls fail all 21 joint tests.
* The wider array includes observers closer to the source. It passes 21 of 21. Both detectors require the address comparison at the same central appointment. In the array the earlier electric readings can precede the address test. Only the sharp address is used with later readings. The precision budgets differ, 10⁻⁶ and 10⁻⁹ per specified real input, plus separate calibration allowances. All numbers are expectations. No shot counts are inferred.

**Every finite positive wait.** The [proof from two calibrated electric increments](PROOF.md) excludes an exact return to zero on this chart. One nonzero write, the registered coherent opening and the free rotation imply a strictly positive ideal array reading at each such wait. Arbitrarily close returns rule out a uniform sensitivity guarantee. At opening the test is exactly zero. Changing the record law, the available comparison, the incoming field or allowing an unread copy of the address changes the premises.

## Audit and replay

This exploratory comparison follows the [three-contact release](../charge_release/README.md). A pilot examined several distances, combinations of adjacent readings and waits before fixing the distant station, the rounded weight 7/5 and the array follow-up. No blinded or preregistered test is claimed. A direct electric and flux recurrence checked the distant means through 151. A separate rational chart calculation counted all 26 positive roots in the strict interval and a higher-precision calculation recovered all array bounds. The checks include a marked path, independent shuffling, inconsistent gain and a damaged response. The terminal analyser, oscillator bracket, clock matching and c5 ground in the source remain supplied. OW-04 keeps its [existing grade for the radiative packet](../quantum_flight/README.md).

At wait 262144 the power of the one-step phase amplifies differences between numerical libraries. Replay permits one division (10⁻¹¹) per real sign component at that wait, a hundredth of the component error budget. It checks the other 20 waits, the stay products and the calibration references exactly. The saved and replayed arrays must each reproduce [all 21 bounds](outside.json) exactly.

From RER, omit `--archive` for the deposited inputs alone. The sharp calibrations and [independent phase comparison](../../row_23/pulse_scale/README.md) are reused. The Lean file checks the finite sum step, with the model attachment and the algebraic-integer proof given in prose.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.joint_birth
p=model/candidate_laws/reciprocal_seam/openwave/row_04/joint_birth
.venv/bin/python -B -m "$m.acquire" --archive
.venv/bin/python -B -m "$m.read"
.venv/bin/python -B -m "$m.outside"
.venv/bin/python -B -m pytest --import-mode=importlib -o consider_namespace_packages=true -q "$p"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$p/Bound.lean")
~~~
