# Work on independently clocked strain arms

The authenticated level-202 centre record has a single occupied port at address 10, encoded by observer word 1024. Keep that word fixed and replay the original selector on its six veto checks and 30 seam addresses. Every start has one of 183 flag labels. The retained branches include the named seam, sign and admission decision. The geometry dial, two range clocks, work reservoirs and reset paths are supplied apparatus. Each bank has 536,870,912 simulated starts. [Frozen design](DESIGN.md) · [Commissioning and joint counts](records.json.gz)

## Range and work measured separately

Two clocks independently calibrate an unstrained reference ruler. Each station uses both clocks to read both directions on the three edges and independently measures the four diagonals. The squared edge ranges predict all diagonal intervals on the held shapes. Those comparisons identify the volume of the declared orthogonal fixture. The signed dilation uses all three lengths \(1+t\). The compensated arm uses \((1+t,1/(1+t),1)\), so its volume is exactly one in the fixture construction and both clocks report intervals covering that value.

Each of the three independent actuator couplings exchanges a calibrated rung with probability equal to the absolute fractional displacement along its axis. The orientation fixes which side supplies the rung. The work records join the three signed supply debits and receiver gains to the same flag, with corresponding refresh, refund and dump records. On the recovery arm, all controller refresh is refunded. A separate calibration reads the energy gap of each actuator and of the controller rung from both phase quadratures. Compare the energy increment of each strain arm before returning the fixture to its unstrained geometry.

| Signed strain strength | Measured dilation volume difference | Forecast pressure from calibration | Measured pressure secant | Compensated work difference |
| --- | ---: | ---: | ---: | ---: |
| 1/64 | [0.08249, 0.10496] | [−0.03147, −0.03103] | [−0.03583, −0.02765] | [0.0004628, 0.0005135] |
| 1/32 | [0.17643, 0.19886] | [−0.03146, −0.03103] | [−0.03338, −0.02931] | [0.0009473, 0.0010020] |

Volumes are in cubic ruler units, work in chart energy units per original start, and pressure in the corresponding energy per volume. The table encloses the intervals from both independent stations and both rulers. It propagates joint 99% counting bounds through the calibrated ratios. The sign convention is minus the work difference divided by the volume difference. The forecast uses the calibrated sum of the three directional responses, divided by the ordinary volume times \(3+t^2\). No held work counts enter that calculation. [Calibration and interval replay](__main__.py) · [Finite pressure, refresh and equal-volume implications](RangedStrain.lean)

Keeping the geometry fixed while changing the original selector gives positive extra work in **[0.003098, 0.003189]** on the held 1/32 arm when the supplied circuit dumps a rung on matched-plus admission. Dumping on the corresponding refusal gives **[−0.003186, −0.003097]**. The refresh-recovering actuator-off circuit has exactly zero debit on every outcome. These controls account for why a controller with the same flags and geometry can contribute a different work term.

## Scope of the inference

The independent volume and work records meet the finite secant premise of the calibrated fixture. In the compensated comparison the same volume has distinguishable work, excluding a volume-only energy potential on this fixture. The measured dilation secant is a property of the directional loads and the commissioned energy reservoirs. Identifying the native controller's energy reservoir, matching an independent proper geometry to that same controller, and transporting the resulting normalized stress remain open for OW-26. No Newtonian coupling is inferred from these data.

From the repository root:

```sh
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row26_stationarity.ranged_strain_work
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row26_stationarity/ranged_strain_work/RangedStrain.lean)
```
