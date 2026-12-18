# A current measured in time and across edges

**2a · Observer measurements.** Receiver 0 compares the change of a current between consecutive active counts with its flow across the edges. The measured change is **0.235 ± 0.075**. The measured edge flow times the specified gain 1/9 is **0.147 ± 0.046**. Their difference is **0.087 ± 0.087**. Reversing the spatial current alone gives **0.382 ± 0.089**. These records distinguish the two orientations. The gain has limited resolution.

[Reader](ward.py) · [Measurements and receipt hashes](ward.json) · [Checks](test_ward.py) · [Instrument and conditional law](../FIELD.md)

## What the receivers compare

Use the [same three settlements](../spectral.json) of 1,280 homes. Receivers 0 and 1279 agree on each active record digest. A count is one completed local repair pass at its origin. After 32 passes, use every disjoint block of eight complete passes, giving 23, 8 and 16 blocks. No measurements after repair enter. This is a further analysis of the same data.

For each block, update the Gaussian predictor through all earlier passes. Inside the block subtract its forecast propagated with the recorded transfers and **without** updating on that block's pointer reports. Use the opening difference Y at the first pass as the anchor. At interior boundaries use the mean of the previous closing Z and the next Y. Both read the same position with separate imprecision. These are actual centered readings. The calculation uses h = 1/3, s = 1/12 and initial variance 3/2 for the predictor.

Let M be the diagonal matrix of corner areas (incident triangles divided by six), and L the unweighted graph Laplacian. For each real mode LFᵢ = kᵢMFᵢ with FᵢᵀMFᵢ = 1, project edge reports on the unit edge vector of differences of Fᵢ divided by √kᵢ. Call the resulting scalar report aᵣ at boundary r, including anchor a₀. Pair it with bᵣ from a **different block** and another mode j. Choose separated bands 1 ≤ kᵢ < 4 and kⱼ ≥ 7 to give a nonzero difference of eigenvalues and avoid the weakest modes. The comparison uses all 116 × 305 mode pairs and all 47 × 46 ordered distinct block pairs.

## The finite identity

At each corner set Aᵣ = aᵣ Fᵢ and Bᵣ = bᵣ Fⱼ. Use the spatial weight f = FᵢFⱼ / Σᵤ Mᵤ(FᵢᵤFⱼᵤ)² so that the time overlap is one. Define the two readings

    Tᵣ = Σᵤ Mᵤ fᵤ (Aᵣᵤ Bᵣ₊₁,ᵤ − Bᵣᵤ Aᵣ₊₁,ᵤ)
    Sᵣ = Σ_{edges u,v} (fᵤ − fᵥ)(Aᵣᵤ Bᵣᵥ − Aᵣᵥ Bᵣᵤ).

Count each undirected edge once. Exchanging its endpoints flips both factors. Collecting terms at each corner gives Σᵤ fᵤ [Bᵣᵤ(LAᵣ)ᵤ − Aᵣᵤ(LBᵣ)ᵤ]. Thus Sᵣ = (kᵢ − kⱼ)aᵣ bᵣ. The reader computes the edge coefficient directly, agreeing with the eigenvalue difference within 10⁻¹⁰. This reduction also shows why summing the anchored products over whole eigenspaces is independent of basis.

For r = 2 through 6 the exact prediction is

    E[a₀ b₀ (Tᵣ − Tᵣ₋₁)] = h² E[a₀ b₀ Sᵣ].

To prove it, condition on the full discrete load paths. The [split comparison](../FIELD.md#one-pass-and-one-clock) leaves the meter noises independent of the allocation signs deciding the paths and stop. The [block law](../FIELD.md#conditional-and-averaged-readings) makes centered blocks independent under this conditioning. They can have different initial covariances. For each block, eliminating the rate from two successive centered passes gives

    xᵣ₊₁ + xᵣ₋₁ = (2 − h²kᵢ)xᵣ + h(ξᵣ,open + ξᵣ₋₁,close) + ζᵣ − ζᵣ₋₁,

where ξ denotes projected momentum recoil and ζ position recoil. Every displayed noise is centered and independent of the opening anchor. Each report at r−1, r and r+1 reads √kᵢ x plus imprecision independent of that anchor. Starting at r = 2 avoids reusing the anchor's imprecision. Hence E[a₀(aᵣ₊₁ + aᵣ₋₁)] = (2 − h²kᵢ) E[a₀aᵣ]. Apply the same calculation to b. Expanding the time difference and factoring the two independent blocks cancels the two constant terms and gives the stated sign and gain. The equality holds in expectation. Individual noisy histories need not conserve the current.

| Boundary r | Time change | Edge prediction | Difference | Reversed difference |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 0.315 | 0.205 | 0.111 ± 0.190 | 0.520 ± 0.186 |
| 3 | 0.456 | −0.094 | 0.550 ± 0.385 | 0.361 ± 0.306 |
| 4 | −0.700 | −0.171 | −0.529 ± 0.302 | −0.872 ± 0.233 |
| 5 | 0.141 | 0.244 | −0.104 ± 0.172 | 0.385 ± 0.171 |
| 6 | 0.962 | 0.554 | 0.408 ± 0.442 | 1.516 ± 0.332 |

The headline averages all five boundaries equally. The estimates at 3 have opposite signs and the estimate at 4 is low. Errors are descriptive delete-one-block jackknife errors. Each deletion removes every pair containing that block on either side and recomputes the whole statistic. The lags share data. The errors omit calibration uncertainty. The supplied h enters centering as well as the prediction, so this comparison alone cannot calibrate h independently.

The two fields are analysis copies from separate portions of the recorded ensemble. This tests the divergence of their relative current. It does not test isotropy of the transverse current, supply the missing spectral weight in the [depth comparison](README.md), or identify physical spacetime geometry.

Run `python -B -m model.candidate_laws.unison.channels.ward` at the repository root to print the measurements. Run `python -B -m pytest -q model/candidate_laws/unison/channels/test_ward.py` to check the signs, block exclusions and saved replay.
