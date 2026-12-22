# Testing a depth translation without folding the frequency

**2a → 2b.** The two positive-frequency ranges on the [20-home observations](WITNESS.md) do not overlap under the fitted wave recurrence. A fresh test on the 1,280-home settlement has overlap. Resolving the linear waves before forming local products restores a positive comparison there, but the measured ratio still fails the translation test. One constant rescaling of the fourth power cannot account for the three windows.

[Acquisition](band_measure.py) · [Projected readings](band_data/probes.npz) · [Reader](band_reader.py) · [Comparisons](band_data/comparison.json)

## The small sphere

Use only the first halves at lags 1 and 2 in the witness. For a symmetric recurrence with matrix T, remove the candidate common mode and take the principal angle θ = arccos(λ/2) at each remaining eigenvalue λ. The estimated positive lines of the local square have energies between twice the smallest and twice the largest angle. For the fourth power use four times those angles. This calculation is for the positive-frequency part of the linear reading. Negative-frequency mixtures are possible in the unprojected finite preparation.

| Estimated recurrence | Square range in radians per count | Fourth range | Gap |
| --- | --- | --- | --- |
| Symmetric measured T | 1.121–2.064 | 2.241–4.127 | 0.178 |
| Common weight on all 30 learned links | 1.230–2.047 | 2.460–4.094 | 0.413 |

These are point estimates under two recurrence models. Some fourth-power lines lie above π. Sampling the products at integer counts treats those lines as lower frequencies of the opposite sign. On these fitted positive branches no narrower common window can supply the missing overlap. This calculation does not attribute the entire [earlier failure](depth.json) to folding.

## What was measured on the larger sphere

Keep the [1,280-home settlement](records/3/home.json) and use independent thermal preparations with mean occupation one. For each of 384 repetitions per lag, every home has a schedule of 448 completed monitor rounds followed by either two or eight free rounds. The table of acknowledgements is shared for each setting. Lags 8 and 2 respectively cover the 8 modes with θ below π/16 and the remaining 633 positive modes. This keeps the sine used below away from zero. The two lags use separate preparations.

The producer simulates the exact Gaussian marginal on those modes. For each positive eigenpair k,V of the weighted incidence Gram matrix BᵀB, the rate weight is V and the difference weight is BV/√k. Orthogonality preserves the independent thermal and Gaussian noises. The local sign vector is drawn at the corners before projection. Discarded modes do not affect the selected reports. All pointer noises, recoils and local shears are included. The filter uses only pre-release readings. On the [existing complete meter transcript](records/3/meter.npz) it reproduces the local reader's forecasts within 7.2 × 10⁻¹⁵.

The new file retains projected early, sign and late readings and both preparation forecasts in single precision. The preceding pointers can be regenerated with seed 180598. This is a simulated repeated-preparation follow-up with a supplied basis, dynamics and canonical detector. It does not repeat the [delivery experiment](WITNESS.md) or infer the large-sphere frequencies blindly. The thermal header is averaged out.

## Reader and prediction

Use h = 1/3 and θ = 2 asin(h√k/2). Set ω = sin(θ)/h. At the assigned lag r put c = cos(rθ), s = sin(rθ), H = s/ω. Subtract the early forecast and its free evolution to obtain Y and R. Write J for the projected sign and Z = R − HJ. For the positive-frequency linear coefficient use

    u = √3 h [Y² − 1/2 + ((Z − cY)² − (c² + H²)/2)/s² + RJ/s] / 4.

The first two terms inside the bracket estimate the release position variance. The quotient with s² estimates the variance of momentum divided by ω². Its two noise subtractions account for early imprecision and recoil. Averaging the linear covariance over the initial oscillator phase removes the anomalous terms. The measured signed response RJ/s estimates 1/ω and selects the ordered positive branch. This is a projection of the linear covariance onto a stationary branch, with the canonical interpretation of a kick supplied. The procedure makes no claim that the original finite history is exactly stationary. The factor √3 h follows from the [patch field units](../chime/FIELD.md) with one count as time unit, action unit one and neighbour spacing 1/(h√(3/2)).

Average u only over degenerate eigenvalues. For area weight aᵢ equal to corner degree divided by six, let Fᵢₙ = Vᵢₙ/√aᵢ. Reconstruct Cᵢⱼ(t) by summing Fᵢₙ Fⱼₙ uₙ exp(−iθₙt). Form **local** Wick covariances 4C² and 128π²C⁴ entrywise. This uses Gaussian pairing. The test does not independently measure connected higher moments. Six independent groups of 64 trials supply the six factors. The first two groups predict from the square. The last four supply the held fourth power. The targets and windows were chosen with access to model diagnostics before running the comparison.

Project each product onto the spatially uniform reading and the mean over the lowest positive triplet, with area weights at both ends. The shared spatial calibration is p² = h²k, respectively 0 and 0.007524. For each summed positive frequency E, [normal translation](CHANNELS.md) requires

    covariance of β = (E² − p²) × covariance of α.

Use identical low-pass weights Wₘ(E) = cos(E/3)^(2m) with m = 8, 16, 32. They decrease over the entire possible range 0 to 4.182 and have small nonzero tails. The broadest has weight 1/65,536 at π. The reader adds the two energies in the prediction explicitly. For the fourth power, expand the weight as a finite cosine polynomial and multiply the four interpolated linear covariances at times 2j/3. The effective Nyquist frequency 3π/2 exceeds the largest fourth-power sum. These fractional arguments evaluate the declared linear interpolation. They are not new timestamps. Spatial products use the actual finite corners, with finite spatial sampling and curvature retained.

## Results

| m | Uniform predicted | Uniform held | Uniform held / predicted | First triplet held / predicted |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 0.02366 | 0.01067 | 0.451 ± 0.039 | 0.457 ± 0.040 |
| 16 | 0.00967 | 0.00345 | 0.357 ± 0.043 | 0.366 ± 0.044 |
| 32 | 0.00436 | 0.00106 | 0.242 ± 0.038 | 0.254 ± 0.040 |

The broad minus narrow ratios differ by 0.209 ± 0.015 and 0.203 ± 0.014 respectively. A common relative gain would require zero. Errors are one standard error from deleting 16 matched groups across the six factors. They describe sampling uncertainty conditional on the supplied detector, basis, dispersion and Gaussian dictionary.

* The signed response relative to the declared transport is 1.0001 ± 0.0032 at two counts and 0.970 ± 0.029 at eight. Using the preceding trial's signs gives −0.0058 and −0.0191. Removing the signed drive from R and setting J to zero leaves the symmetric estimates unchanged but drops the broad uniform ratio to 0.108.
* Supply a synthetic β covariance by differentiating the measured square twice in time and subtracting the spatial term. Its windowed values agree with the independent energy sum within 4.6 × 10⁻¹⁷.
* Using the exact finite quiet variances in place of observed amplitudes gives uniform ratios 0.467, 0.369 and 0.246. The discrepancy survives this replacement. Finite geometry, omission of the common mode and finite product resolution remain relevant. The test excludes this finite translation dictionary at these scales. It gives no verdict against a successive flat-patch and continuum limit.

From the repository root the following commands replay the projections and comparison. The acquisition replay expects the same numerical eigensolver basis within degenerate spaces.

```sh
.venv/bin/python -B -m model.candidate_laws.chime_v2.band_measure
.venv/bin/python -B -m model.candidate_laws.chime_v2.band_reader
```
