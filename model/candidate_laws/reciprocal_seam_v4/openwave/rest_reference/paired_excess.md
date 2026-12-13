# Can the same five charge readings tell two energy estimates apart?

**Yes, in all twelve catalogue settings under the stated error limits.** The measured difference is positive in ten settings and negative in two. Both estimates describe excitation above the lowest line of a prepared triple. Their difference tells an observer which calibration is being used. It cannot supply an absolute energy zero.

[Entry lookup](energy_index.md) · [Shared calculation](energy_index.py) · [All twelve checks](test_energy_index.py) · [Charge records](charge_energy.json) · [Stationary controls](charge_lift.json)

## One set of trials

Use the [two charge questions](charge_energy.md#why-five-frequencies-suffice) at A, with a blind wait and three possible delays, and the [repeat calibration](charge_lift.md) on independent stationary preparations. For example, A,H,B are 1442341204,1442341236,1442341207 on panel 00. These simulated follow-ups use Level 202 radius 13,952, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Keep the fixed exterior, parked faces and both continuing counts. All prices below are **radians per two counts**, with no calibration to seconds.

A starts with one sharp arrangement. The five charge frequencies plus normalization form y. The response R maps six stationary populations to those records. On each line i calibrate qᵢ, the phase selected by the bounded generator of the two visits, and pᵢ, the stationary response per count to varying their duration. Line 0 is lowest for both on every tested setting. Preserve the distinction between their two zero points.

    bᵢ = (qᵢ − q₀) − 2(pᵢ − p₀)
    coefficients = bᵀR⁻¹
    difference = coefficients · y

The **same** measured y enters both estimates. Combine coefficients before taking absolute values. Each of the five frequency residuals is bounded by e = 2 × 10⁻⁵ + 2(.17¹⁰ + 10⁻¹⁰) under the charge comparison. The normalization has zero error. With phase radius α on each line and duration radius δ per count the total bound is

    2α + 4δ + e Σⱼ₌₁⁵ |coefficientsⱼ| + 10⁻⁹.

The calibration contribution uses that the true populations are nonnegative and sum to one. The numerical pad covers the small solve residual. No independence of the errors is required. The duration bank has its own simultaneous coverage. The charge and repeat tolerances are experimental requirements.

| Panel | Sweep excess minus duration excess | Upper error bound |
|---|---:|---:|
| 00 | +.005656 | .000867 |
| 06 | −.009074 | .000946 |
| 09 | +.001779 | .000969 |

Even the smallest margin after errors exceeds .00081. Panels 06 and 07 are negative. Adding the separate excess radii resolves just panels 00, 02, 04 and 10. On 09 it loses the sign. The [independent sweep comparison](../consensus/three_way.md) checks the price convention on each preparation. The paired estimate measures a discrepancy that changes with input. A common price per conserved stock cancels separately from each excess.

Each eligible issuer links to its two settings under `two_link`. In `charge_lift` read `sweep_minus_duration_excess` together with `paired_radius`. The entries share twelve calibrations. They are predictions for specified follow-ups, with no claim of 164,592 independent observations of a rest energy.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.energy_index" --issuer 1442341204
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_energy_index" "$p.test_charge_lift" "$p.test_additive_clock"
~~~
