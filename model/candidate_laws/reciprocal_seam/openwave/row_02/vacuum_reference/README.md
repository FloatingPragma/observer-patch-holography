# Row 2 · A field-powered energy reference

**Result.** The native Level 202 receiver remains vacant at every tested field input. A separate gauge-balanced conversion bench resolves a neutral gap when the charge-carrying reference gap is independently fixed in the fixture. The registered law supplies neither that conversion nor a measured reference value. Row 2 remains on HOLD. [Earlier field-source comparison](../../row_09/FIELD_SOURCE_THRESHOLD.md) · [Criterion and same-excitation audit](../measurement_audit/README.md)

## Test the native receiver on its own wiring

Use the authenticated radius-3,000 Level 202 camera. The archived route identifies the formation at offsets **1569405423–1569405422**, receiver **1569405421**, and adjacent double-load probe **1569405418**. Run the field-only source on the same six-gateway loop with all stocks vacant, including the probe. This way a double already loaded in the detector cannot supply an occupied receiver during the source stroke. The existing matched occupied and vacant readouts separately check instrument discrimination. [Selected route and occupied control](../../row_09/SHARD_RECEIVER.md)

For each of four initial circulations, including one in each direction and one of magnitude $2^{20}$ in whole electric units, record 64 field updates. At each update compare ordinary repair and booked exchange on each gateway. Across **3,072** completed material comparisons the receivers remain vacant and the field's independently computed quadratic budget is unchanged. One example starts with 3 squared-field energy units. The largest synthetic circulation starts with $3\cdot 2^{40}$ in those units. These are exact finite comparisons, without physical field-strength or SI assignments. [Native receiver records](native.json) · [Independent LDC WebAssembly replay](verify_native.mjs)

The native branch audit checks 220 completed repair terms and 196 swap terms at four incoming fluxes. Every permitted material term conserves weak and colour inventory separately. The face update affects only the field. Allowing more time or arbitrary circulating input therefore cannot create a weak stock from an empty face on this interface. There is a separate gauge restriction. The weak central element fixes the field and vacancy and changes the sign of a single weak fundamental. Equivariance forces a scalar field-only transition amplitude to vanish. A common-hypercharge singlet made wholly of native stocks has $2N_C=3N_W$ and leaves the shift $N_W-2N_C/3$ invisible. The native three-colour determinant plus one weak stock can supply a conjugate representation, but its joint production threshold with the target still has $(N_W,N_C)=(2,3)$. [Checked implications](VacuumReference.lean) · [Native singlet thresholds](../VACUUM_THRESHOLD_SCAN.md)

## Test a supplied source and reference

Use a ready reference singlet and a conjugate weak doublet of hypercharge $+1/2$ in the same chart as the target doublet. Couple an energized field and vacant receiver to the joint weak singlet $(|U,\bar U\rangle+|L,\bar L\rangle)/\sqrt2$. Both components balance electric charge and hypercharge. The replay checks the diagonal weak generators and both charge sums on the contracted pair. A terminal reference read of $\bar U$ heralds the neutral output. All three detector readings, vacant, neutral and charged, are kept. The co-located gauge chart, degenerate weak output arm and off-diagonal coupling are supplied. The default native source has zero conversion amplitude. [Probe and all simulated counts](reservoir-scan.json)

The pulse acts with a fixed coupling $g=1/2$ for exposure $t=3/2$. Neither value changes across the scan or between the two synthetic receiver gaps. An uncoupled field-clock comparison reads both quadratures at each frequency. The fit uses 89 separate frequency settings and the neutral detector counts. Three off-grid frequencies are held out for each fixture.

| Synthetic receiver gap | Gap inferred from detector records | Simultaneous 99% interval |
| --- | ---: | ---: |
| 1.734375 | 1.74023 | 1.63513–1.83215 |
| 2.173828125 | 2.17139 | 2.08582–2.26233 |

All six off-grid detector banks agree with the predictions after propagating the field-clock and counting bounds. Disconnecting the conversion produces zero occupied clicks. The switching and source work balance closes in expectation in the supplied model. The fixture specifies the energy of its ready-singlet to charge-carrying dual transition as $5/8$. This number is an input to the test, with no inferred value on the Level 202 receiver. Adding $1/4$ to the target and subtracting $1/4$ from the reference leaves the complete detector curves identical. A field-clock or an oscillator frequency calibration within the same reference charge sector does not determine the reference transition cost. [Scan and detector equations](reservoir_scan.py) · [Exact allocation identity](VacuumReference.lean)

## The missing comparison on the candidate

The singlet bench validates the sensitivity of a proposed detector. A native measurement still needs an admitted source or absorption coupling and a **separately calibrated energy change on the charge-carrying reference transition**, with the same field dressing and any boundary, recoil and binding contributions included. An equivalent direct route would transfer the upper to a bank carrying its same weak representation with an independently known occupied–vacant energy. Native transfer to a second uncalibrated weak site leaves the unknown offset in both arms. The current measured upper/lower gauge differences also need a separate work or phase calibration before they can be used as a physical energy gap. [Neutral detector and formation work](../../row_09/SHARD_RECEIVER.md) · [Same-tag donor control](../defect_comparison/electron_decision/rest_readout/README.md) · [Splitting the compensated line](../../row_09/COMPENSATED_REFERENCE.md)

If the line and its reference, boundary and recoil costs are measured, the theorem subtracts those contributions and adds the independently measured lower–upper gap to give the charged energy. The one 511 keV anchor applies only after these native measurements establish that dictionary. A held-out independent energy record on a separated pair can then test 1,022 keV, with its interaction accounted for. [One-neutral calibration theorem](../defect_comparison/electron_decision/rest_readout/ConstituentCalibration.lean#L75)

## Replay

From RER with the sibling Collider checkout:

```sh
study=model.candidate_laws.reciprocal_seam.openwave.row_02.vacuum_reference
python3 -B -m "$study.native" --verify
node model/candidate_laws/reciprocal_seam/openwave/row_02/vacuum_reference/verify_native.mjs
python3 -B -m "$study.reservoir_scan"
(cd Lean && lake env lean -DwarningAsError=true \
  ../model/candidate_laws/reciprocal_seam/openwave/row_02/vacuum_reference/VacuumReference.lean)
```

The native replay authenticates the LDC camera through the existing route verifier. The reservoir command reproduces the supplied [reservoir scans](reservoir-scan.json) in the project NumPy environment.
