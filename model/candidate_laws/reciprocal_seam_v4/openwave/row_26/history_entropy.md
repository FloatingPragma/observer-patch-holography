# One observer can weigh the full reference modular change

**Holder 481 can recover the derivative of the entire five-holder entropy at the supplied reference.** A second stationary comparison raises this reading while lowering the active duration price. It takes no spectral measurement on the tested input. The calibration uses the registered contact sequence and the chosen reference.

[Calculation](history_entropy.py) · [Decoder and controls](history_entropy.json) · [Independent comparisons](test_history_entropy.py) · [Return frequencies](single_history.json)

## 2a · What 481 measures

Use [the Level 4 preparation](shared_relays.md) on 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. On a fresh copy at each delay, read the same colour chart at release and after n continuing records. Keep the probability Rₙ of matching, including all three initial colours. The first read disturbs this copy. Use R₀=1 and the nine delays 2, 7, 9, 10, 11, 13, 14, 18 and 19. Withhold R₈ as a consistency check. For the separate active price comparison include R₁.

Assume stationarity under the complete AB sweep, invariance under common colour rotation and support in the span of the common two-colour planes. These conditions apply before measurement. The [one-observer calculation](single_history.md) gives ten independent readings including normalization. Here is how to use them.

* On that support the sweep has ten distinct multipliers. The corresponding projector ranks are 21 once, 24 four times and 15 five times. The permutation representations for partitions (5), (4,1), (3,2) occur once each in the binary three-plus-two block and have dimensions 1, 4 and 5. Each multiplier there is simple. Restoring three colours gives the rotation multiplets of dimensions 21, 24 and 15 by Schur–Weyl decomposition. Rotation invariance and stationarity make each block uniform.
* For projector Pⱼ of rank dⱼ, compute the row of calibrated return probabilities Mⱼₙ on Pⱼ/dⱼ including the first read. Any admitted input yields a mixture of these rows. Let pⱼ be the weight of the **reference** on that projector. The reference modular price per outcome is Kⱼ = −ln(pⱼ/dⱼ).
* Solve Mc = K on the specified ten columns. The reported coefficients act directly on the observed R. For a change from the reference ρ₀ to a trial ρ, c·ΔR is the entropy derivative in nats along ρ₀ + t(ρ−ρ₀) at t=0. This follows by differentiating the probabilities on the common support. A finite entropy change also subtracts relative entropy. The calibration holds K fixed.

For the [active duration price](live_source.md), use the same nine delays to recover x on the outer link and 3−4R₁ for y on the inner one. The change is 2g Δ(x+y) radians per continuing count. The common electric term cancels.

| Direction from reference | Whole modular change | Active price change |
|---|---:|---:|
| 1% toward uniform | +.00551315 | +.00263317 |
| Uniform | +.55131517 | +.26331655 |
| Second harmonic | +.14368645 | −.04925805 |

These agree with the [separate joint receiver](live_source.json). The sign reversal rules out any single conversion between these derivatives. It leaves the regional weighted comparison intact.

## Precision and a withheld comparison

On the simulated calibration the sum of absolute coefficients excluding R₀ is below 34.516. An absolute error of .00001 per measured return in **each** of two trials costs less than .000691 nats on a difference. For the active price the bound is 2·.00001·(π/2)(4.04+4) < .000253. To predict R₈ replace K by column 8 of M. Including its measurement the comparison costs at most 2.657 times the return error plus coefficient rounding. The stored coefficients reproduce every calibration row within 6 × 10⁻⁹ in the numerical check. These estimates presume the supplied source and reference calibration. They omit any physical error in that model.

The control matching all launch triples misses the held rate by .003997. The odd-second-link control misses by .080739. A passing eighth delay alone cannot certify the assumptions.

## An optional local averaging instrument

Even a fixed orientation can give the same invariant score. Require that the **common rotation average** of the input meets the hypotheses. The gates commute with common rotations, so averaging just the chart at 481 has the same effect on its return. For the score this works because K itself is invariant. This procedure does not recover orientation-dependent information.

Choose a unit ray, test its projector at both stops, and score three times the probability of two yes answers per launch. The average equals the three-colour match rate on the invariant preparation. The effect contains three copies of the projector, two around the initial input and one at the end. The test uses a finite third moment. Choose 1, 2 or 3 supported coordinates with probabilities .15, .40, .45. Choose the subset uniformly, use equal magnitudes and choose each relative phase independently among fourth roots of unity. The 31 settings give the sum of the six permutation matrices divided by 60, the uniform complex-ray third moment. A pure sweep eigenvector in a fixed plane passes the independent score check. The precision budget above applies to the resulting **scaled** rates.

**2b remains open.** A local reading of this modular quantity does not supply a proper clock, a boundary area, a gravitational stress identification or an absolute mass.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.history_entropy"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_history_entropy"
~~~
