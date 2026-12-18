# Does the fourth power measure a derivative into a third direction?

**2a → 2b.** It fails a common spectral comparison on the available fully settled Unison spheres. This exclusion concerns one finite decoder. [Inputs and plan](../SPECTRAL_PLAN.md) · [Reader](../spectral.py) · [Data](../spectral.json)

Receiver 0 reconstructs the same active records as receiver 1279 on seeds 1804, 2804 and 3804. Use the [eight-pass estimator](../COVARIANCE.md) after the first 32 local versions, with 23, 8 and 16 disjoint blocks. The first block of each successive three estimates the square and the remaining blocks estimate the fourth power. This is an ensemble comparison across three independent settlements. There are no post-stop measurements.

The measured quantity Q of one mode in one block estimates the trace of the centered quadrature covariance in rotated units. The positive energy coefficient of the phase-averaged ordered two-point function is √3 h (Q+1)/(4ω). The one comes from the canonical response, and √3 h converts to the [patch units](../FIELD.md#the-continuum-implication). Keep h = 1/3, θ = 2 asin(h√k/2), ω = sin(θ)/h and the supplied graph eigenbasis. Average estimates only inside degenerate eigenvalues. The projection selects a stationary positive-frequency component. It does not prove that the raw transcript is stationary or uniquely quantum.

At each corner pair evaluate the resulting covariance C with factor exp(−sθ) per line. This Laplace weight evaluates a positive-frequency spectrum without folding the energies of products. It gives no extra recorded ticks. Compute the local Wick covariances 4C² and 128π²C⁴ with distinct blocks in each product, averaging all ordered choices without replacement. Independence holds conditionally on the load paths under the calibrated Gaussian instrument. The predictions use Gaussian pairing. No independent fourth-order non-Gaussianity test follows from them.

Project onto the constant spatial test and each of the first three nonzero eigenspaces, averaging equally within each. For squared spatial momentum p² = h²k, compare the fourth-power result with (∂²/∂s² − p²) applied to the square, as required by [normal translation](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1113). No fit of a relative gain is made. The ratio should be one in the limiting prescription.

| s | Uniform measured ratio | Finite mixed prediction | Ideal quiet sphere | Lowest triplet measured |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 2.175 ± 0.237 | 2.120 | 2.110 | 2.185 |
| 1 | 1.359 ± 0.212 | 1.305 | 1.297 | 1.367 |
| 2 | 0.677 ± 0.209 | 0.621 | 0.616 | 0.684 |
| 4 | 0.353 ± 0.244 | 0.278 | 0.275 | 0.359 |
| 8 | 0.175 ± 0.227 | 0.092 | 0.091 | 0.172 |

Errors are descriptive delete-group jackknife estimates over consecutive groups of up to three blocks within each preparation. Groups can have unequal size. The ratios are correlated and can be biased when their denominators are noisy. The ideal finite comparison alone already violates the scale-independent equality. Dropping the ordering term gives ratios 0.553 and 0.168 at 0.5 and 2. Receiver 0 resolves a change in the normalization under this control. None of this proves the measured canonical interpretation is unique.

A [second experiment](PLAN.md) compares the square scale with a direction-sensitive current constructed on independent blocks. The [initial numbers](current.json) are exploratory. The first transverse group gives 0.31 to 2.04 across the five arguments and 1.09 at 4. A single favorable window gives no common calibration.

From the repository root run `python -m model.candidate_laws.unison.spectral` and `python -m model.candidate_laws.unison.channels.current`.
