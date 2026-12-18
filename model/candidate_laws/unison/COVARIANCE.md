# 2a · How large are the centered fluctuations?

**The held readings are low.** Observer 0 obtains a normalized amplitude of **0.910 ± 0.037** across the 254 held modes, against a finite prediction of 1.0005. The discrepancy is 2.11 standard errors using the predicted sampling variance. Doubling the quiet covariance gives a clearly distinguishable reading. The lowest three modes alone cannot resolve that difference.

[Measurement code](covariance.py) · [Values and receipt hashes](covariance.json) · [Delivered columns](observer.py) · [Field implication](FIELD.md)

## What the observer used

On the 1,280-home settlement, receiver 0 recorded 220 active passes. The last receipt arrived at local count 267 and the seal at 268. Only the combined opening, rate, closing and signed transfer records of the active passes enter the main measurement. The hands verify the length of the active clock. There is no release probe. The reader sees no oscillator trajectory or random seed.

Use the [field proof's horizon](FIELD.md#why-a-typical-record-is-long-enough) of 213 passes. The first 106 passes prepare the first forecast. Thirteen complete, disjoint blocks of eight then cover passes 107–210. The eight-pass width is an analysis choice. At each start recompute the conditional means using all preceding reports. Propagate them through the block using the recorded transfers with no pointer updates. Subtract those forecasts from the 24 readings of each positive mode. Removing all reports from the last block onward leaves all starting forecasts exactly unchanged.

The main calculation uses the declared detector with h = 1/3, s = 1/12 and initial variance 3/2. The [passive calibration](PASSIVE.md) uses modes k ≥ 6. The held set k < 6 is separate from that calibration, although its measurements have already been used for other tests. This is a further analysis of one history.

## Estimate the covariance without imposing its value

For ω² = k(1−h²k/4), let u denote the centered opening quadratures in units (√ω x, p/√ω). The [conditional law](FIELD.md#conditional-and-averaged-readings) for one residual vector is

    r = L u + D e,     Q = D Dᵀ.

The two columns of L propagate unit inputs through the eight monitored passes. The 48 columns of D propagate the six independent imprecisions and recoils per pass with their calibrated standard deviations. Construct the linear estimate and its detector covariance by

    W = (Lᵀ Q⁻¹ L)⁻¹ Lᵀ Q⁻¹,     v = W r,     C = W Q Wᵀ.

The maximum absolute error in WL = I is below 7 × 10⁻¹⁶. Hence E[vvᵀ − C] equals the opening covariance G in these units. This identity works for arbitrary G independent of the subsequent noises. The amplitude is the mean of ‖v‖² − tr C. The held mean detector subtraction is 1.366. The quiet prediction is tr(I/2) = 1. The finite comparison propagates the mixed input covariance through the actual prefix length of each block. The prefix filter and the detector correction use the instrument model.

| Modes | Count | Amplitude ± block error | Finite prediction | Model error | With measured calibration |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 < k < 6 | 254 | 0.910 ± 0.037 | 1.0005 | 0.043 | 0.913 |
| 0 < k < 1 | 27 | 0.628 ± 0.197 | 1.0002 | 0.212 | 0.634 |
| Lowest triplet | 3 | 0.709 ± 1.008 | 1.0019 | 1.092 | 0.722 |

The subsets overlap. The block error is the sample standard deviation of 13 block means divided by √13. For the model error, each independent mode and block contributes 2 tr[(G + C)²] to the variance of the sum by the Gaussian fourth moment. Divide its square root by the number of terms. These calculations condition on the load history and the stated instrument. The last column repeats the calculation with h = 0.333149 from the high modes and 1/s from the split contrast. It tests sensitivity to this calibration change. It does not include a full calibration uncertainty analysis.

On the held modes a doubled quiet covariance predicts 2 with model error 0.060. An unsuppressed independent thermal covariance at each block start predicts 3.568 with model error 0.094. These alternatives change the conditional input to a block while keeping the same detector. They are comparison distributions, not additional simulated histories. Omitting the transfers **inside** each block while preserving its prefix raises the measured amplitude to 0.973 ± 0.034, closer to one. The amplitude alone cannot identify the coupling. The [odd and even transfer comparison](PASSIVE.md#does-repair-itself-matter) tests that link separately.

## An endpoint product with no noise subtraction

Use the first opening and last closing residuals of each block directly. Write d = 2ω r₁ r₂₄/k and c = cos(8θ), with θ = 2 asin(h√k/2). The first imprecision is independent of the last reading. Quiet propagation predicts E[d] = c. A frozen quiet coordinate predicts one. Their contrast is the mean of (d−1)(c−1) divided by the mean of (c−1)². Its predictions are one and zero respectively.

Across the held modes the product is 0.485 ± 0.254 against the finite 0.249. The contrast is **0.988 ± 0.304** against the finite 0.994. Below k = 1 the product is 1.744 ± 2.245. For the lowest triplet it is 30.77 ± 16.67 against 0.769. The increasingly large imprecision after dividing by k makes those comparisons inconclusive. These data test finite conditional fluctuations. They cannot by themselves establish the continuum limit or distinguish the canonical interpretation from the same Gaussian observation probabilities.

Run from the repository root with
`python -B -m model.candidate_laws.unison.covariance`.

## Later preparations

[Available-block check](available.json) uses the same start at version 107 and the same width eight on the later 1,280-home preparations. Neither reached the original horizon 213. This follow-up keeps all available complete blocks with no change to the primary test. The 98-pass preparation supplies none. The 167-pass preparation supplies seven through version 162. Its held amplitude is **1.00005 ± 0.03845** against 1.00051 with predicted standard error 0.05817. The 27 long modes give 0.816 ± 0.352. The lowest triplet gives 0.006 ± 0.749 with predicted standard error 1.488. The lag contrast on all held modes is 0.840 ± 0.535. These are uncertain measurements of the calibrated conditional quantity. No saturation of the quiet bound follows on the lowest modes. Reproduce with `python -m model.candidate_laws.unison.covariance --available`.
