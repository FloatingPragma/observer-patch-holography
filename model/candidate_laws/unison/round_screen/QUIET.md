# The 96 reports before launch

The [longer signal calibration](spectra/identification/RANGING.md) covers every repeat through its stop and tests the muted reply. It leaves the opening fluctuation test unchanged.

**2a.** On the [five-trip settlement](records/series/) the first 96 passes allow a calibrated prediction of the subsequent fluctuations. All later drives, including replies, are registered. The prediction is close to that of a displaced vacuum on 25 modes. Its independent test on that very settlement is unusually low. Two repetitions pass the test. These are statements about one specified instrument. A classical linear process with the same noises gives identical pointer probabilities.

[Reader](quiet.py) · [First results](quiet.json) · [Repeat plan](QUIET_PLAN.md) · [Trials](repeat.json) · [Tests](test_quiet.py)

## A bound before the clock starts

Use the [conditional recursion](CONVERGENCE.md) on the delivered projections from home 0. Use only the prefix of each source through active count b to estimate its contribution. Reconstructing that prefix in a single inbox can take longer. The numbers in the file include the predicted position and momentum from the actual reports. In normalized coordinates (√ω x,p/√ω) let G be the conditional covariance of a mode after the closing recoil. For each mode write

    N = (tr G − 1)/2
    M = (G₁₁ − G₂₂)/2 + i G₁₂.

These are the occupation and anomalous moment of the centered mode in the canonical instrument. The largest singular value of G−I/2 is N+|M|. The Gaussian conditional covariance is independent of the numerical reports, while the displacement depends on them. The bound does not estimate these covariances by averaging a single realization.

Compare a second process at this boundary with the **same** conditional displacements but vacuum covariances for these 25 modes. Leave all other modes, loads, reference phases and all future instruments alone. The low modes factor conditionally because the full linear observation and recoil covariances are diagonal across orthogonal modes. Components in the left null space of B are pure imprecision. Load contrasts are independent. No relay reading has crossed threshold in this prefix.

For one mode the overlap with the displaced ground ray is det(G+I/2)^(−1/2), by the integral of the two normalized Gaussian Wigner functions times 2π. The product p of the overlaps is therefore the joint probability of the product ground projection. A purification with squared overlap p with the ground ray times an environment vector follows by normalizing its component on that ray. The pure trace distance is √(1−p). Discarding systems and applying any common subsequent instrument, including a feedback policy and stopping rule, can only reduce that distance.

| Counts used | Sum N | Max N + abs(M) | Bound on difference in event probability |
| ---: | ---: | ---: | ---: |
| 32 | 0.04347 | 0.15124 | 0.18848 |
| 64 | 0.00524 | 0.01878 | 0.06664 |
| 96 | 0.00186 | 0.01064 | 0.03441 |

The entries round upward. This controls every subsequent bounded decision with the same finite propagation and detector. It supplies no such bound for unbounded field powers, changed dispersion, or a physical clock. For a normalized free-mode quadrature at each of two ages, the two-point correction is at most N+|M| by the unit norms of the rotation rows. The commutator is unchanged. Wick errors for a specific polynomial require propagating those errors through its own pairings.

## An independent check on the same meters

For counts 97 through 195 use the recorded transfers and launch columns to subtract the forced response and propagate the prefix mean. Do not refit that mean. At each step the impulse is fixed before the next reading. Conditional on the prefix and allocation contrasts, subtracting the response recursively gives exactly the centered linear process, even with a feedback policy. The identity holds for each realization of the noises. Conditioning additionally on the return pattern would bias the test.

For each mode stack the 297 residual values in r. In the notation of [the estimator](../covariance.py), let L propagate the normalized starting pair and Q be the noise covariance from all later recoils and imprecisions. Put

    W = (LᵀQ⁻¹L)⁻¹LᵀQ⁻¹,     Z = Wr,     V = G + WQWᵀ.

Then WL = I and Z is centered Gaussian with covariance V. Sum ZᵀV⁻¹Z over the modes. An additional isotropic classical opening displacement of variance t ≥ 0 per axis would instead give V+tI. The file gives the log likelihood of nominal versus t = 1 and 4 and the upper endpoint obtained by inverting the lower 5% chi-square tail. A null endpoint means **even t = 0 is below that tail**. It is no evidence for a zero upper limit.

| Seed | Duration | Statistic for 50 axes | Upper endpoint for t |
| ---: | ---: | ---: | ---: |
| 4804 | 195 | 30.873 | Empty |
| 9804 | 997 | 51.948 | 0.4941 |
| 13804 | 420 | 47.805 | 0.3748 |

For 4804 the lower tail is 0.0153, and for the nested first nine modes it is 0.00864. The direct conditioning test verifies the filter against the full Gaussian Schur complement. The [two repetitions](repeat.py) use the first two qualifying allocation histories in the fixed sequence. Durations in order were 191, 180, 88, 997, 100, 166, 93, 420. Both complete histories settled. The preselected sum 99.753 on 100 degrees of freedom gives two-sided p = 0.9763. The original low value remains in the evidence. The checks do not test every covariance perturbation. In particular they cannot resolve the small predicted occupations independently.

**Later false crossings.** On both long repeats, the first five trips agree with the 195-count history. Starting at count 317 the raw reader repeatedly fires with no new probes. Its earliest calibration tail has expired. Both full lists are retained. The revised reader `repeat.supported` ends its report at the first expiration, count 316, and gives no subsequent classifications. It never supplies a missing tail with zeros. This restriction follows inspection of the repeats. No further returns were scheduled. The [capped budget](SERIES_MEMORY.md) does not cover either long history through settlement.
