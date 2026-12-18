# What the forecasts establish

**2a · Receiver 0.** The target is a later reading that will enter the very same versioned journal. On the prospective preparation the last active write is 167. At version 79 the receiver can use the opening headers and the first 32 complete sets of reports from all homes. It issues an estimate for source version 87. Its own three closing reports occur then. The last of the 1,280 homes' version-87 packets can reach it by version 134. Observer 1279 can independently recover the same comparison. Both finish with active packet digest `357541cba83948163537a54ccc05ef87b1fc4ba3892ff085b190572c7eee8e84`.

[Prediction protocol](CHECK.md) · [Online reader](issued.py) · [Actual issues](records/prospective/issued.jsonl) · [Edge predictions](records/prospective/issued.npz) · [Answers](issued.json) · [Independent window calculation and controls](continuum.json)

## Effective field used for prediction

A complete geometry-independent fit is not claimed. From the opening incidence make a two-dimensional surface of equilateral triangles of side one. This supplied metric is piecewise flat, with twelve exceptional vertices. Take a scalar wave on this surface with continuous time and speed c per active commit. The natural spatial operator is the nonnegative Laplacian of the intrinsic metric. Use a finite element approximation to its eigenvalues. For a triangular mesh of edge length a with adjacency A and degree D, the conforming linear stiffness and consistent mass matrices are

    S = (D − A)/√3,       M = √3 a² (D + A)/24.

Find the ordered positive generalized eigenvalues λ of S relative to M after one and two subdivisions. Only the decoder refines the mesh. No extra cells are simulated. Keep the measured coarse mode shapes from the signed incidence B, with BᵀB eigenvalues k. Pair low eigenvalues by increasing rank, within degenerate groups to numerical precision. This is a spectral approximation. The mesh difference is a diagnostic, not a certified bound. There is no independently measured smooth metric here.

Use the opening and closing gradients X and Z projected on Bv/√k and the rate P projected on v. Estimate the gain h from k ≥ 6 by the [independent report identities](PASSIVE.md). No nominal gain, clock angle, oscillator state, noise draw or seed enters the frequency fit. The calibration c = √(3/2) h uses the supplied triangular metric and measured gain. Predict the **continuum** frequencies c√λ on all k < 1. These are 27 real projected modes in seven frequency groups on the 1,280-home sphere. The separate [lattice check](PASSIVE.md) uses the discrete dispersion relation and a wider band.

For one mode let w = √(3λ/2). Over the preceding 16 active versions fit only amplitudes A and B of

    G(t) = A cos(hwt) + B sin(hwt).

Here t is in versions relative to the latest complete source row. Fit X at the opening, Z at the closing and P at the midpoint. The rate model is G′/(h√k), with twice the weight of each position report. This uses the admitted relative detector normalization. Hold these two coefficients fixed to forecast. The controls predict zero, fit a constant to the position reports, or reverse all input rate signs. The calculation is a short-window approximation to the driven field. No later transfers are known. It is possible to do worse than zero by overfitting the noisy starting data.

## Three different comparisons

1. **First attempt.** The single opening pair plus rate loses to zero on the 220-pass record at every tested lag, even with later transfer values given. At eight the errors are 18.02 versus 15.93. See `forecasts` in [the numerical record](continuum.json). This is a conditional reconstruction.
2. **Retrospective forecast.** After seeing that failure I changed the estimator to 16 versions. On seed 2804, chosen before seeing its readings, calibrate on the first half and predict in the second, as [specified](CHECK.md). At eight the mean squared errors are 12.945 versus 16.409, 19.750 and 16.598. The source rows are chronological, but identifying the first half requires the final length. This test assumes the journal has already arrived.
3. **Forecast during repair.** [The relay](versions.py) computes the complete front from previous-version references. It releases rows to the reader once their furthest origin is within range. At version v this gives the row through v−47. The gain estimate uses only the first 32 such rows. At every active commit from 79 the reader predicts the closing at v+8, a propagation distance of 55 version intervals. It flushes a digest of the predicted edge vector and current local record to a separate file before returning control to the repair loop. It has no terminal length or future gains. The program makes no further repair pass to expose a target. Addresses 1804 and 2804 replay the first two preparations with all previous measurements checked. **Seed 3804 was first run with the issuing reader attached.** The hash log checks consistency, with no external timestamp service.

All errors below are mean squared errors against newly measured closing gradients projected on the 27 retained directions. Each individual forecast was committed as an edge vector. A second window implementation on the sealed journal reproduces the scores and computes the controls. Only targets occurring before or at the stop can be scored.

| Seed | Active writes | Answered / issued | Wave | Zero | Constant | Reversed rate | Raw three edges, wave / zero |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1804 | 220 | 134 / 142 | 13.55 | 16.43 | 17.56 | 16.13 | 43.57 / 43.64 |
| 2804 | 98 | 12 / 20 | 13.52 | 17.83 | 20.05 | 17.09 | 28.86 / 29.04 |
| 3804 | 167 | 81 / 89 | 14.30 | 17.63 | 18.75 | 17.34 | 28.81 / 28.99 |

The 3804 record improves on zero by 18.9% in the long modes and 0.64% in the three raw readings. All seven groups improve on zero there. One group loses on each earlier preparation. In every run the last eight predictions are unanswered, including the one at the stop. The windows overlap heavily. These are descriptive errors on three histories, with no independence assumption or significance claim. The 320-home archive permits only three such retrospective forecasts and loses to a constant. At 80 homes the band is empty.

In the full-history frequency comparison on 1804 the largest difference between mesh predictions is 0.041 Fourier bins. The predicted peaks differ from the observed peaks by a mean of 0.239 bins and a maximum of 0.424. On 2804 and 3804 the mean errors are 0.276 and 0.376, and the maxima 0.410 and 0.686. The 3804 record therefore misses the half-bin comparison. These fit results came from actual measurements on the supplied surface. An infinity of continuum models can agree on a finite band.

## What the quantum comparison adds

The [conditional field calculation](FIELD.md) is a separate implication, with limits in a specified order. It centers the readings on forecasts from earlier versions, removes calibrated detector covariance and uses the canonical action and response to supply the ordering. For a fixed finite smooth measurement menu in that domain it gives the relativistic free Gaussian limit. The [measured normalization](COVARIANCE.md) differs from the ideal finite prediction by 2.11 predicted standard errors across the held band. The lowest triplet is too noisy to certify the quiet variance. The classical Gaussian model gives the same passive reading probabilities. An arbitrary microscopic label, a change of operation or an unresolved short history is outside this continuum claim.

The [full report score](versions.json) also includes all high-frequency and null channels. It tests a finite driven noisy lattice instrument with calibrated apparatus. The ideal likelihood of the full public transcript factors into the opening distribution, independent split differences, conditional Gaussian reports, deterministic contact and consent updates, and the hand probabilities given the changes. The reader scores the Gaussian and split factors and separately tests the hands. It does not score every possible instrument as a continuum observable.
