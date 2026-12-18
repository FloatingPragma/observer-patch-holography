# Maximum randomness with a hotter reference

**1 and 2a · What the completed journal retains.** Receiver 0 estimates the variance of the initial corner quadratures from the actual measurements made during repair. On the six saved preparations together the 95% interval is **1.456 to 1.635**. The declared value is 1.5. The hotter reference gives 2.914. The smallest sphere by itself favors the hotter alternative. All intervals assume the specified response, noise and Gaussian family.

The same estimator gives a [maximum randomness](../../../../docs/BASIS.md#the-three-premises) statement on completed records even when the reference uses a different thermal preparation. It requires a bound on the observed quadrature energies and a condition on how long opportunities to measure last. Those conditions have content. Without them a competing distribution can win.

[Readout](thermal.py) · [All preparations and digests](thermal.json) · [Independent likelihood checks](test_thermal.py) · [Original opening budget](../PREMISES.md#a3-and-the-choice-of-reference)

## Readings and controls

Use every opening average, rate and closing report, from the first active pass through the last, on each originating home's own clock. The last home and home 0 agree on the active digest. The reader verifies the load services, forms the signed transfers J, and subtracts their forced response. In the [Gaussian measurement equations](../FIELD.md#one-pass-and-one-clock), the contrasts that determine J and the stopping pass T are independent of the initial quadratures and measurement noises. Conditional on that discrete schedule the remaining vector is

    R = reports − response(J) = M X + ε,    Cov(ε) = K > 0.

The linear response M and noise covariance K use the comparison calibration alone. X is an integration variable. The reader never sees it. The nominal symmetric opening variance is v = 3/2 in each component. The hotter Gibbs reference proportional to 2^(−number/2) gives w = 1/2 + 1/(√2−1). The cold product control uses 1/2. None of these variances enters construction of the estimator.

In an orthonormal eigenbasis of I = Mᵀ K⁻¹ M, for each eigenvector e with eigenvalue λ > 0 form

    U = eᵀ Mᵀ K⁻¹ R / λ,        n = 1/λ.

Under a Gaussian opening of variance a, the U are independent centered normals with variances a+n. Equivalently whiten by K and resolve the mutually orthogonal visible columns of M. Only the common position is invisible for T ≥ 1. The opening differences see all other positions and the first rates complete the rank. At T = 0 no such reading exists. The program computes I and the right hand side by sequential whitening with deterministic starting coordinates. It propagates their two response columns alongside the predictor per mode. K includes the disturbances of the monitored passes. The unused orthogonal noise is identical under all three preparations.

Conditional on the schedules, Σ U²/(a+n) has the chi-square distribution with one degree per visible direction. Invert its central 95% range. The individual intervals are exploratory, with no correction across the six tests. Pooling assumes independent runs with a common opening variance and fixed gain. No direction was removed on the basis of its outcome.

| Homes | Seed | Active passes | Directions | Opening variance interval |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 1801 | 6 | 23 | 1.667–7.344 |
| 80 | 1802 | 61 | 83 | 1.198–2.665 |
| 320 | 1803 | 65 | 323 | 1.330–2.011 |
| 1,280 | 1804 | 220 | 1,283 | 1.301–1.617 |
| 1,280 | 2804 | 98 | 1,283 | 1.389–1.716 |
| 1,280 | 3804 | 167 | 1,283 | 1.414–1.748 |

For 4,278 directions the central range is 4,099–4,461. The statistics are 8,755 for the cold control, 4,366 for the nominal and 2,614 for the hotter control. These distinguish preparations in this calibrated family. They give no separate proof of a quantum measurement or an exact variance inequality. A classical linear Gaussian source gives the same test. The log likelihood of the field data favors 1.5 over 2.914 by 227.06 natural units pooled, with a contribution of −1.91 from seed 1801. This ratio concerns the thermal change alone.

## A3 on the completed public record

Fix the graph and law. Use the compatible cover of completed public active journals and their joint copy in [the opening argument](../PREMISES.md#a3-and-the-choice-of-reference). Every patch being scored retains the opening, all J, T and the delivered meter columns. Use any positive weights. The realized law σ draws the stated seven-label opening and variance v. Reference τ draws uniform three-valued loads and variance w. Both use the same fair allocation procedure, priorities, meter dynamics, hand and delivery. A competitor may correlate its reports or change their conditional distributions within the legal support. The following are *ensemble* constraints, separately at each sphere size.

1. The expected count C of opening nonsingles is at most 2N/7.
2. At every positive integer t, the probability of having at least t active passes is at least the probability under the stated fair load preparation. That comparison can be made using the load records alone. Keeping the same opening and fair service process suffices.
3. At each available T, for each visible information coordinate require E[U² | T] ≤ v+n. The weaker total bound within each degenerate information eigenspace also suffices, since the likelihood weights there coincide. Cross-correlations, higher moments and the invisible common position are unconstrained by this test.

For σ all three bounds hold with equality by construction and the measurement equations. For a change of T the coordinates and n are recomputed for that length. Let d(T) be the field divergence at that length, with d(0) = 0. On each completed patch the log ratio is

    log(dσ/dτ) = N log(15/7) − C log 5
                 + ½ Σ [log((w+n)/(v+n)) − (1/(v+n) − 1/(w+n)) U²].

This follows by whitening the conditional field likelihood as above. The contrasts, priorities and hand have identical conditional laws at fixed opening and allocation path. Redundant journal copies do not multiply the likelihood. Its sufficient statistics survive restriction to each stated patch. Under σ the conditional expectation of the sum including its factor ½ is

    d(T) = ½ Σ (r − 1 − log r),        r = (v+n)/(w+n).

Removing a deterministic response leaves the same zero-drive Gaussian comparison at every path of a given length. The shorter comparison is a marginal of the longer one. Thus d(T) increases weakly by data processing and is bounded by the finite divergence of the initial Gaussian vectors. This argument compares the fixed-length noise experiments, without requiring nested events of *exact* stopping length. The absolute expectation of the log ratio is finite under the three bounds since the number of visible directions is bounded at fixed N.

By condition 3, the competitor's conditional expectation of the field term is at least d(T). By condition 2, its average of d(T) is at least the realized average. Condition 1 gives the same inequality for the opening term. Therefore every competitor ρ with finite divergence obeys

    D(ρ ‖ τ) − D(σ ‖ τ)
      = D(ρ ‖ σ) + (Eρ − Eσ) log(dσ/dτ) ≥ D(ρ ‖ σ).

The positive weighted sum is minimized uniquely on the determining cover. This proves an output statement for the ideal records. It does not transfer automatically to rounded outputs, partial inboxes or arbitrary premeasurement quantum patches.

## Why the duration condition matters

Take the same opening and priorities, and condition on them. Reweight each legal allocation path by exp(−d(T)) divided by its conditional mean. Retain the nominal conditional field and hand laws. Conditions 1 and 3 still hold. Relative to τ the combined conditional path and field cost is now −log E[exp(−d(T))], strictly below E d(T) whenever d(T) varies. The reweighting admits fewer long paths. It can change the conditional allocation probabilities, so it is a competitor only when that fairness constraint is relaxed. The comparison shows why an unconstrained entropy principle cannot be inferred by simply passing a thermal input through the detector. With no field bound, keeping the nominal load process and using the hotter conditional reports also lowers the cost.

This result adds a thermal comparison to the earlier A3 statement. The interaction, hand and their strengths still enter through the chosen apparatus. No selection of those parameters by entropy follows.

Run `python -B -m model.candidate_laws.unison.randomness.thermal` and `python -B -m pytest -q model/candidate_laws/unison/randomness` from the repository root.

## Does the temperature comparison survive finite precision?

Yes on the six archived allocation paths for the [split bins and capacities](../capacity/README.md). The [reader](binned.py) uses width 2⁻¹² on the opening average, standardized contrast, rate and closing report. It checks the transfers again after rounding. A tail is an unavailable reading. Digests tie the paths to the [capacity bounds](../capacity/results.json). These are rounded ideal measurements. No claim of having run the full large quantum cutoff circuit follows.

Let δ be the rounding error in the three combined pointer columns. In whitened report coordinates the normalized estimates U/√(a+n) are orthogonal projections followed by contractions of factors √(n/(a+n)). The change in the square root of the pivot is therefore at most ‖K⁻¹ᐟ²δ‖. Independent imprecisions make K at least the diagonal of their variances, even with measurement disturbance. For step width Δ the squared error bound summed over preparations is

    Σ s (Δ/2)² [number of Y and Z values + 2 × number of rate values].

The contrast fixes the allocation sign and adds no error to this estimate. The resulting norm bound is 0.05724. The [enclosures](binned.json) of the analog pivot are 8,744.7–8,766.2 for the cold control, 4,358.1–4,373.4 for the nominal preparation and 2,608.1–2,619.9 for the hotter control, rounded outward. Only the nominal interval lies in the central range.

For the nominal law, the sum of the pathwise bounds on a cutoff flag or tail is below 6.31 × 10⁻¹¹. Conditional on these load paths, the difference between ideal binned and finite probabilities of any given bin decision is at most half the sum of the trace norm bounds. This probability comparison uses the nominal thermal preparation. The cold and hot controls here are models tested against the same recorded bins. Their quantum cutoff errors have not been bounded. The enclosures use the analytic rounding bound with floating-point evaluation of the matrices. There is no interval arithmetic certificate for that evaluation.

Reproduce with `python -B -m model.candidate_laws.unison.randomness.binned`.
