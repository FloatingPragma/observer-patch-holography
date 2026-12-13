# Which clock predicts a selected stationary transition?

**A single sweep between the two possible intervention times separates the phase and duration predictions on all twelve settings.** Waiting 22 sweeps gives opposite signs. This is an internal transition with the same stocks throughout. It cannot detect a common energy per stock.

[Per-attempt frequencies](transition_clock.json) · [Calculation](transition_clock.py) · [Independent parity check](test_transition_clock.py) · [Charge calibration](charge_energy.md)

## One extra local question

Use the same H–A–B preparations, field settings, exterior and matched continuing counts as the charge calibration. On panel 00 A,H,B are 1442341204, 1442341236, 1442341207. Release 20261203-electric-seams-v1, Level 202 radius 13,952, seed 2026120202, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07 supplies the wiring. The reports here are simulated follow-ups.

Prepare the lowest even line e of the two-count sweep U. B tests Q, presence of the neutral upper. Combine occupancy and charge without retaining any additional outcome. Use a balanced control to ask once, either immediately or after n sweeps. Recombine at that common stop without a timing mark. Keep both output signs. A no flag scores zero. This needs a calibrated control phase, coherent storage of the flag, identical elapsed counts including waits and a supplied stationary launch. The two arms have the same free evolution. Only the question time changes.

Use [the two charge questions at A](charge_energy.md#why-five-frequencies-suffice) after recombination, including the random wait. On fresh copies record the port and yes flag jointly with each charge history. Prepend the joint port and flag rate to the five unconditional rates. Multiply by row four of the stored inverse response, counting from one. This gives the frequency W of the lowest odd line o per original attempt. Keep every miss in the denominator. The receipt gives these estimates as `read` and the separate direct projection as `target`. Small negative estimates near zero are left unclipped.

## Make the prediction before using the delayed records

First measure M on Qe alone using the same charge reader. Take the calibrated [sweep phase gap](README.md#did-the-line-reach-b) Δ independently. For each sign the accepted amplitude and its target weight are

    x± = (UⁿQ ± QUⁿ)e / 2,
    W± = |⟨o,x±⟩|² = M(1 ± cos(nΔ))/2,    M = |⟨o,Qe⟩|².

The e launch and o reader select this transition even when another pair has the same gap. The comparison is insensitive to the sign of Δ and whole turns. Substituting twice the calibrated duration difference per count for Δ tests whether that response generates the relative phase. One sweep is the shortest nonzero delay at the same visit boundary. At zero the two alternatives coincide. The one-sweep contrast exceeds the duration prediction by more than .0117 per attempt on every panel. This is the intervention spacing only. The subsequent charge reader still requires its own delay and records. Use 22 sweeps as an exploratory setting and reserve 23 as a separate numerical check. No delay supplies a fitted parameter.

| Panel 00 | W plus | W minus | Phase prediction for difference | Duration prediction |
| --- | ---: | ---: | ---: | ---: |
| 1 sweep | .110009 | .023271 | .086737 | .073662 |
| 22 sweeps | .132815 | .000465 | .132350 | −.126662 |
| 23 sweeps | .103738 | .029542 | .074197 | −.104570 |

Across all panels M lies between .111 and .134. At both longer delays the measured differences exceed .031 while the duration predictions fall below −.026. A surviving time mark gives M/2 on either port. Replacing the upper question by a lower question gives zero transition since it preserves neutral exchange parity. A phase common to every arrangement multiplies both arms equally. These comparisons distinguish an observable relative frequency from a duration cost. They do not identify preparation work, a freely moving particle or an absolute rest mass.

**Resolution.** The absolute sum of the six inverse coefficients is below 39. The [charge error bound](charge_energy.md#why-five-frequencies-suffice) b also applies to subnormalized inputs of trace at most one, allowing 10⁻⁵ absolute error per joint frequency including success. Each estimate costs at most 39b < .000783. For the phase prediction add .135n times the phase gap error to this allowance. For the duration prediction add .135 × 4n times the per-line duration radius, giving less than .00155 total. These sensitivities assume the supplied preparation, timing and control. A phase drift in the timing control could imitate a different line.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.transition_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_transition_clock" "$p.test_charge_energy"
~~~
