# Two timing comparisons with an unchanged total source score

**The first weak readings can leave the total longitudinal score unchanged exactly. Observer 483 can still detect a change far from the senders.** A clock experiment that relies on a stationary source must check where the response goes.

[Detector](material_clock.md) · [Calculation](pulse_balance.py) · [Readings](pulse_balance.json) · [Independent frequency checks](test_pulse_balance.py) · [Every even gap](pulse_profile.md)

## 2a · Which records change?

Use the [six holders](../row_26/six_radii.md) 288–291–290–481–483–480, numbered from zero. This is a simulated follow-up on the Level 4 preparation, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the same exterior, starting A, and the same continuing records including waits. Use I/729 − tJ/6 with the reversal J on the six marker words and zero elsewhere. Compare t=1/128 to t=0. The score Q starts at 16/3+t/3.

Keep the [two appointments](material_clock.md). At the first one only, 288 and 291 choose independent fair signs and apply the signed phase with probabilities a=1/9 and b=1 respectively. Keep all trials, including blanks. At count seven both make a weak read with ε=1/√27. Pooling its answers erases a fraction h=1/14 of the coherences between the two local alternatives. The gain is g=3√3/14. The two differences in the remote + hit frequency between positive and negative settings, averaging over the other sign, are

    (S₀,S₁) = −3tg(a,b)/64 ≈ (−.00001510,−.00013592).

At the second appointment, an even gap of at least eight counts from the first, use full pulses and sharp terminal reads. The [same disturbance bound](material_clock.md) leaves a second contrast of magnitude greater than .022|t| in each direction, pooled over the first answers. Indeed 3/64 − (√295/32)(1−√3/2+2h)/6 > .022. The receipt lists selected gaps.

## 1 · Why the first comparison preserves Q

Let Xⱼ connect j to 5−j with unit entries in both directions. The pooled pulses add t(1−√3/2)(aX₀+bX₁)/6 to the preparation. Even before pooling, the affected coherences span more than any three consecutive holders, so the ordered local scores at launch are unchanged. Free visits preserve their sum.

Propagate each Xⱼ for seven visits, then read the B-origin total. The changes multiplied by 128 under full erasure on site 0, site 1 or both are

| Input | 0 | 1 | Both |
|---|---:|---:|---:|
| X₀ | −68 | −78 | −46 |
| X₁ | −22 | 39 | −5 |

The uniform reference is preserved after averaging. Erasing the undisturbed reversal at this stop changes only the long X₀ and X₁ terms. The table therefore gives the entire shift in total, weighting each single erasure by h(1−h) and the double by h²,

    ΔQ = t(1−√3/2)h[(−146+100h)a+(17−22h)b]/768 = 0.

The earlier all-on settings give slope .332653798723 after the read. Here the pooled total slope is 1/3 until the second launch for any such gap. No conclusion follows for a selected first answer, the second intervention, or the energy of the apparatus.

## 2b · Check the local effect independently

On equivalent copies stop immediately after the first read. Observer 483 compares with 480 on 45 and, on other copies, with 481 on 34 after just the 45 turn. Use four shared bases, p=1−2 Pr(equal), and combine the first p with twice the second. Relative to no probe on the same preparation the local score shifts by

    δq₄ = t(1−√3/2)(16a+42b)/768
        = −(1−√3/2)(16 S₀+42 S₁)/(36g).

The prediction is positive at t=1/128. At count eight the coefficient 16a+42b becomes −10a−12b. [At every eligible later launch](pulse_profile.md) at least one mirrored comparison detects a difference in expectation. Thus Q alone cannot certify that timing, pressure and area were compared on an unchanged profile. These are material comparisons. Assigning a gravitational lapse requires the [independent survey and stress test](../row_26/angular_area.md).

Run from the repository root.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.pulse_balance"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pulse_balance" "$m.test_pulse_profile"
~~~
