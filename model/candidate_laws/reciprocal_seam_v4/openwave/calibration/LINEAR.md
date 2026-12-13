# What do the two charge lines predict without an applied field?

**Every even sweep gives equal normalized returns for the broad and fine disturbances. Every odd sweep gives opposite returns.** The distinction survives arbitrarily small changes in the prepared mean charge. The two lines also predict a differential response to an external field under an extra interpolation assumption. The registered experiment admits only integer external readings.

[Terminal frequencies](linear.json) · [Calculation](linear.py) · [Checks](test_linear.py) · [Integer-field screening](SCREEN.md) · [Row 23](../row_23/README.md)

## Disturb the initial charge with the exterior fixed

Use the [same Level 1 guide](SCREEN.md#two-spatial-scales-one-calendar) at u = 0 throughout. Holders 2, 5 and 21 compare terminal lower frequencies p and the two mean electric readings F = p Z. They stop after n complete sweeps, two of their matched continuing records per sweep. Use fresh copies and no in-flight tags.

Write v = (1,1,1)/√3 in order of lower location. For pattern h let W = diag(Z h). The unit vector along (I − vv†)Wv is

    broad h = (1, 1)     w = (−1, 0, 1)/√2
    fine  h = (1,−1)     w = (−1, 2,−1)/√6.

Prepare (v ± εw)/√(1+ε²), retaining each term's electric writes. The difference of the two initial mean fields is parallel to h. For ε > 0 define

    K(n) = h · [F₊(n) − F₋(n)] / {h · [F₊(0) − F₋(0)]}.

The two cross terms have common factor 4ε/(1+ε²) in numerator and denominator. The squares cancel. This finite contrast therefore equals the ratio of derivatives at ε = 0. Use ε = 1 for the strongest signal. The two denominators then read 6.531973 and 3.771236. With errors at most .01 thirds per mean cut reading, the absolute error of the ratio is at most .08/(3.771−.04) < .022 for |K| ≤ 1.

## Read the modes from one sweep and predict the others

Remove the common phase of the uniform preparation and call the sweep M. For each w replace ± by z = 1, −1, −i, i at ε = 1. With p(z) the vector of terminal lower frequencies,

    Mw = (√3/2) [p(1) − p(−1) + i(p(−i) − p(i))].

This follows from Mv = v and the uniform amplitude at each holder. The two w and v form an orthonormal basis. Thus the eight settings reconstruct the sweep from local probabilities with a calibrated preparation phase. Neither charged eigenmode has to be launched.

For the [registered rate](../local_energy/BRANCH.md), neglecting a common scalar phase, each gate is I − (1+i)Pⱼ with Pⱼ the projector on the unit adjacent difference. Multiplication on the plane perpendicular to v gives trace −3i/2 and determinant −1. The eigenvalues are λ₁,₂ = (±√7 − 3i)/4, with measured phase gaps 0.848062 and 2.293531 radians per sweep. On this plane let Πⱼ = (M−λₖI)/(λⱼ−λₖ), k ≠ j. The broad weights w†Πⱼw are 1/2 ± 1/√7. The fine weights reverse them. This follows also from their sum one and the respective one-step real expectations ±1/2.

    K(n) = Re(w† Mⁿ w) = Σⱼ (w†Πⱼw) Re(λⱼⁿ)
    K_fine(n) = (−1)ⁿ K_broad(n).

The last line uses λ₂ = −conjugate(λ₁). The zero-field predictions at later stops use no new gain or time fit.

| Sweeps | Broad | Fine | Marked broad | Marked fine |
|---:|---:|---:|---:|---:|
| 1 | .5 | −.5 | .375 | −.125 |
| 2 | −.125 | −.125 | −.40625 | −.03125 |
| 3 | −.625 | .625 | −.539063 | .554688 |
| 4 | −.96875 | −.96875 | −.353516 | −.330078 |

The control copies the initial lower location once to an unread register. Both launch distributions stay identical to their respective coherent trials. Their differences still propagate by the probabilities |(Mⁿ)ᵢⱼ|². The exact parity relation fails. This differs from marking the uniform launch in the [external-field experiment](SCREEN.md), where all three probabilities become 1/3 and no matter response remains.

## A derivative diagnostic for the external source

The [registered constructor](../../dynamics.py) requires integer fluxes. To diagnose the integer measurements, interpolate the specified quadratic price at u = αh for real α. Only this calculation uses hypothetical fractional fields. Mixing two integer source settings would interpolate their outputs and would recover their secant instead.

The two measured frequencies alone do not fix response amplitudes. Use the reconstructed Πⱼ, the contact order, the independently calibrated g and χ, and the assumption that the electric term acts throughout each visit. Put c = exp(−2ig), b = (1−c)/(2ig), B = I+(c−1)P₂. Dropping the common unperturbed phase, the sweep derivative acting on v is

    k = −2iχ [ B (I+(b−1)P₁) + I+(b−1)P₂ ] Wv.

Indeed the derivative of each visit inserts 2χW once, integrated over its unit parameter. The remaining rotation on the difference projector averages to b. Summing the insertion across n successive sweeps gives Σⱼ Πⱼk (1−λⱼⁿ)/(1−λⱼ), up to a common phase direction. Differentiating h · F(n)/2 gives

    G′(n) = 1 − Re Σⱼ sⱼ (1−λⱼⁿ),
    sⱼ = −v† W Πⱼ k / (1−λⱼ).

| Profile | Re s₁ | Re s₂ | Mean derivative through 128 | Long derivative average | Actual ±1 long secant |
|---|---:|---:|---:|---:|---:|
| Broad | .426538 | −.004490 | .579676 | .577952 | .603326 |
| Fine | .000233 | .052658 | .946778 | .947109 | .947239 |

The long average removes the oscillating terms because neither multiplier equals one. The independent calculation checks the matrix derivative and centered differences in the interpolation. The broad integer probe departs appreciably from the differential prediction. The fine response depends mainly on the higher transition. Neither transition identifies the lightest physical charged excitation, so no universal running onset follows.

## Replay

Release `20261203-electric-seams-v1`, Level 1 seed `2026120113`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. From RER omit `--mounted` for the deposited wiring.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.calibration.linear --mounted
    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/calibration/test_linear.py
