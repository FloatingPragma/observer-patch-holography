# Unison Dwell

**A measurement on one small sphere can calibrate a clock comparison on another.** Local time sharing is detectable. The best behaved version preserves a positive scalar evolution but its records barely distinguish local curvature from a change of clock. There is no identified Standard Model particle, physical de Sitter scale or gravitational coupling here. [Unison Arc](../unison/round_screen/README.md) remains the reference law. The search continues.

[Experiment order](PLAN.md) · [40 full recordings](records/) · [Manifest](manifest.json) · [Replay](verify.py) · [Limits on the geometry](LIFT.md)

## 1 · One additional decision

Keep Arc's fair pair service, randomized opening, monitored pin and edges, actual stop, copied commitments and seals. No external launch. At a corner, reserve half of the next exposure if the last measured rate reached twice its additive meter error. The first decision is free of any reservation. Each home records the decisions at its three corners. The controls use independent bookings. This threshold, allocation rule and the supplied round chart are design choices.

| Version | Small spheres | What the experiment settles |
|---|---:|---|
| [Dwell](law.py) | 8 | Slowing links and hands leaves the uniform oscillator untouched. A single clock conversion fails with that standard. |
| Fixed reference | 8 | Disable the feedback. Keep the decision column. This checks active Arc measurements. The journal format and delivery hand are different. |
| [Action](ACTION.md) | 8 | Weight all coherent local terms by the available share. Rate forecasts and hand signs prefer the common coupling to the fixed control. The extra spatial curvature term for conformal coupling is missing. |
| [Conformal](curvature.py) | 8 | Include that term with its theoretical coefficient. Its quadratic form has a negative direction on 340 of 358 Level 2 writes. This calculation uses coefficients recovered from the records. |
| [Reserve](RESERVE.md) | 8 | A local average with memory guarantees positivity. This introduces one real share reconstructed at each corner from the public past. Its variation becomes small as the mesh refines at fixed optical duration from opening. |

Every sphere settled. The 40 records contain 1,881 active writes per source when summed across trials, with 1,068 strict repairs in total. Each run has its own clocks. L1 means 80 homes and L2 means 320. Commitments at homes 0 and 79 or 0 and 319 gave matching active digests on each trial. Calls to the disabled control, new couplings and trials belong to this Python candidate. It has no public Collider kernel.

**What survives a law change.** Every coherent correction is a local position or momentum shear at a fixed earlier decision. The additional step uses previous neighbour records. The common signal cancels in the simultaneous comparator difference. Thus the iid fair signs and the [load termination argument](../unison/PREMISES.md) survive in exact arithmetic. Condition on the same signs and priorities when comparing legal disjoint service orders. Every pass compares forward and reverse service, and every receiver checks the recorded splits. A floating tie aborts. Every decision is predictable from the earlier rate records and the public calibration. This gives a way to recompute the control without borrowing another run's noise. No all-orders quantum confluence claim follows just from two schedules.

## 2a · Predictions an observer can check

On Action, 80-home rate data selected the half share from twenty values. It predicted 7,558 hand signs on different 320-home trials with Brier loss 0.12448. Even the best constant speed on the test set gave 0.13507. [The single-home check](LOCAL.md) is weaker. The share preferred by early signs at home 0 failed a directional motion test. The declared half share was compatible with both instruments.

On Reserve, a [round 2+1 scalar comparison](SPECTRUM.md) with a predictable mean clock gives close log scores for nine angular rate components. A common extra rest gap is unresolved. This test uses the measured rates and the actual transfers. The mode basis, gain, ordering of the coherent strokes and per-write meter errors are supplied. There is no reconstruction of every observable. Applying the [Arc latitude construction](../unison/round_screen/LATITUDE.md) would first require the corresponding positive-frequency ordered correlations on this changed instrument. The Arc two-channel estimates are not measurements on Reserve.

## 2b · Which gravitational inference remains open?

The [four-outcome comparison](MOTIF.md) supplies a coarse entropy identity on Dwell. It lacks the matched fixed-volume area calibration and a physical stress reading. The [geometric check](LIFT.md) compares two candidate optical descriptions on Reserve. In this fixed spatial metric a lapse alone cannot generate a varying normal energy density by the Einstein constraint. There is no justified transfer from the different experiments to a common source, physical volume, expansion or gravitational constant.

The variants preserve the load experiment and the projective hand instrument. Neither the maximum-randomness reference nor the finite oscillator cutoff proved for earlier calibrations automatically transfers. Sharp hand readout does not establish the full gauge algebra. This experiment does not discharge the OPH premises or any complete OpenWave criterion. Particles would need a reproducible identity, free transport, charge and interaction readings on the same law. A fitted spectral gap alone could not supply them.

## Replay

From the theory repository root with NumPy, SciPy and pytest, run

~~~sh
p=model.candidate_laws.unison_dwell
root=model/candidate_laws/unison_dwell/records
python3 -B -m "$p.verify"
python3 -B -m pytest -q model/candidate_laws/unison_dwell/
~~~

The [manifest](manifest.json) SHA-256 is `0f81c4b991362cfac2b4e3e0b4dc9770959c59a5d4c2bec015c461f593ee2cfb`. Each directory contains the actual compressed journals and meters and the opening and settlement data. Verification reconstructs both deliveries, audits the decisions, checks every active and local commitment, and compares the digests with the analysis. Add `--regenerate` to verify all 40 bookings bit for bit on a matching numerical platform. Cross-platform differences in individual floating values can change digests. The archival data remain the primary comparison.

To recompute the reports in this directory from the archived trials, run

~~~sh
python3 -B -m "$p.local" "$root" > "$root/../local.json"
python3 -B -m "$p.motif" "$root" > "$root/../motif.json"
for reader in read transfer curvature reserve lift spectrum
do
  python3 -B -m "$p.$reader" "$root"
done
~~~

All experiments use recorded origin writes and actual sign resets. The optical unit is a calibration of the instrument. A seal or delivery is never counted as propagation time.
