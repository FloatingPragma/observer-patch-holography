# Which field predicts the received readings?

**2a · Conditional 2+1D comparison.** On the first 96 active writes of the Arc series, the realized log likelihood of Arc divided by that of the round continuum instrument was **−0.02012 nats through degree one** and **−0.11071 through degree two**. The two instruments assigned similar densities to these outcomes. On the same reports Arc gained **255.69** and **448.42** nats against the frozen control. A large launch or a wider band can distinguish Arc from the round model.

[Reader](likelihood.py) · [Scores, diagnostics and receipts](likelihood.json) · [Tests](test_likelihood.py) · [Comparison instruments](../FIELD.md) · [Fixed-band limit](../CONVERGENCE.md)

## Who read what

Homes 0, 15 and 1279 verify the same sealed 195-write [series](../records/series/). This comparison ends at write 96, before the pulse and all replies. The 32-write prefix primes each model's predictions for writes 33–96. There is no refit or reset. The full score includes the prefix. For other settlements home 0 and the last home verify the [delivered packets](../receive.py) and score the entire active history. They use each origin's active commitments in order, excluding forwarding and seal versions. This is a retrospective comparison after delivery.

Condition on the allocation, priorities, comparison differences, resulting transfers and stop. The two equal-precision seam readings have a mean independent of their difference given the field signal. The difference controls the odd-load sign, so conditioning preserves the centered measurement and recoil laws under the [ideal instrument](../../FIELD.md). The scored launches are fixed at opening or absent. No post-launch feedback is used in the series comparison.

The [round chart](../geometry.py), the [pinned operator's eigenbasis](../bands.py), detector gains, thermal preparation and clock conversion are supplied. For an eigenvector v of the calibrated operator BᵀB with eigenvalue k, project positions on Bv/√k and rate on v. The opening combines the mean of the seam pair with the opening pin. Closing combines the final seam reports with the closing pin. Project the **recorded** transfers and pulse through the same drive map in every model. No simulator trajectory, fitted pulse frequency or noise-cancelling repeat enters.

## Scoring one write

The finite instrument uses position kick a = −hk/2, drift b = h and the same closing kick, with h = s = 1/3. The comparison uses a = −ω tan(hω/2) and b = sin(hω)/ω, the exact split rotation of the round conformal mode of frequency ω = √(3/2)(ℓ+1/2)/R. Pair modes in increasing k with groups of 2ℓ+1, including the uniform oscillator. Both retain the same finite position gain √k and intermediate split-rate convention. Frozen sets a = b = 0 while retaining drives, detector noise and recoil. These are fully specified alternatives.

Predict each scalar pointer from earlier reports, starting from zero mean and covariance 3I/2. For pre-read mean m, covariance V, detector row f and imprecision variance r, compute

    S = f V fᵀ + r,      z = (y − f m)/√S,
    log p(y | past) = −(log(2πS) + z²)/2.

Update the estimate by the Gaussian conditional mean and covariance, add conjugate recoil and apply the next shear. The opening, rate and closing imprecision variances are 1/s, 1/(2s), 1/s. The corresponding recoil variances are sk/4, s/2, sk/4. The first kick includes the common drive. The reader sums differences of log densities of **the observed y**. Positive scores favour Arc. A near-zero score alone cannot establish equivalence.

## Where agreement ends

Each column is cumulative through the specified angular degree. Rows with matching allocation labels share random inputs across preparations and cannot be counted as independent replicas. No records are subtracted. Numbers are rounded in nats.

| Preparation | Writes | Arc/round ℓ≤1 | ℓ≤2 | ℓ≤4 | Arc/frozen ℓ≤1 |
|---|---:|---:|---:|---:|---:|
| L2 1803 unforced | 65 | 0.035 | −0.005 | 19.014 | 285.62 |
| L3 series before pulse | 96 | −0.020 | −0.111 | −0.028 | 255.69 |
| L3 1804 unforced | 220 | 0.104 | −0.023 | 2.785 | 722.69 |
| L3 2804 unforced | 98 | −0.006 | −0.346 | 1.651 | 103.31 |
| L3 3804 unforced | 167 | −0.008 | −0.112 | 4.013 | 276.25 |
| L3 41004 unforced | 388 | 0.014 | 0.031 | 16.060 | 775.46 |
| L3 1804 pulse | 220 | 4,662 | 224,938 | 10,531,795 | 8.67 × 10⁹ |
| L3 2804 pulse | 98 | 1,774 | 99,290 | 4,568,524 | 3.62 × 10⁹ |
| L3 3804 pulse | 167 | 3,336 | 168,479 | 7,875,225 | 6.48 × 10⁹ |

On series writes 33–96 alone the scores through degrees one and two are −0.02524 and −0.04575. The older [series calculation](../series.json) already contains the full-prefix realized scores beside its model bounds. The reader here independently reproduces them, reports individual stroke contributions and scores the additional unforced histories. On the three large pulses of 262,144, the first write alone gives 987, 922 and 1,022 nats through degree four. These discrepancies survive using each measured drive without subtracting a fitted background.

**Diagnostics.** Under the specified Gaussian model the standardized innovations are independent unit normals, conditional on the exogenous paths. The sum of squares has a chi-square law with one degree per report. For the round model on the series through degree one this gives 1,141.83 on 1,152 reports, two-sided tail 0.843. Through degree two it gives 2,530.77 on 2,592 reports, tail 0.396. The sum of products at successive writes in each matching mode and stroke, divided by the square root of the number of such pairs, gives −0.250 and −0.238. This lag statistic has null variance one. In the frozen control it reaches 14.69 and 17.07. Numerical tail values of zero in the file denote floating-point underflow.

An acceptable total square can miss a systematic difference. On 41004 through degree four the round model gives a two-sided tail of 0.261 while losing 16.06 nats. For any single fixed comparison the likelihood ratio has mean one under the alternative. The conditional probability under that alternative of a log score at least 16 is therefore at most exp(−16). This is a per-comparison calibration. The histories, windows and nested bands here are development data with multiple comparisons.

The [earlier 0.00645 and 0.06239 bounds](../README.md) concern probability differences for every event on the two series menus under the stated instruments. They are model implications. The signed scores above answer which models predict these realized records. Neither result establishes a unique field, a proper clock, an independent vacuum preparation or a probability bound on a different detector.

## Replay

From the repository root omit the optional archive argument to print the five bundled comparisons. Supply the four L3 [unforced](quiet.py) directories to regenerate all nine. Tests compare the innovations with dense Gaussian conditionals, perturb a future reading, reproduce the earlier series figures and verify the score decompositions.

~~~sh
python3 -B -m model.candidate_laws.unison.round_screen.spectra.likelihood --natural /path/to/unforced --output model/candidate_laws/unison/round_screen/spectra/likelihood.json
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison/round_screen/spectra/test_likelihood.py
~~~
