# Does the fourth power measure a derivative into a third direction?

**2a → 2b.** It fails a common spectral comparison on the available fully settled Unison spheres. This exclusion concerns one finite decoder. [Conditional continuum implication](LIMIT.md) · [Measured current](WARD.md) · [Inputs and plan](../SPECTRAL_PLAN.md) · [Reader](../spectral.py) · [Data](../spectral.json)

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

## Why a new gain cannot fix both ends

The [support check](support.py) uses the triangulations in the two receivers' matching active records. It asks what even the ideal positive-frequency control could do on each finite projection. It uses **no measured amplitude**. The [numbers](support.json) below are coefficients in that control, separately from the measured table above.

Let θ₁ > 0 be the first retained energy in radians per active write. The position difference detector omits the common mode. At uniform spatial weight the lightest pair in the Wick square has energy 2θ₁. For eigenfunctions orthonormal in the area weights, the uniform projection of their product is δᵢⱼ/√area. Thus the coefficient after applying the second derivative is strictly positive whenever this lowest band has positive weight. The fourth power has no line below 4θ₁. Multiplying both Laplace transforms by exp(2sθ₁) and taking s large gives different limits for every finite constant gain. The paper's common cubic phase leaves pair weights unchanged. This is an exact obstruction to equality for all s on that finite projection. It does not forbid an approximation on a restricted band.

For the transverse current the problem is reversed. The program proposes an inversion from the first three modes, then verifies on integer indices that it is an involution reversing every oriented face and preserving area. The first triplet is odd to numerical precision. If it is odd, every triple product of those modes integrates to zero. The corresponding oriented triangle determinant can be nonzero. Reversing orientation changes its sign and leaves the power unchanged. Project onto that triplet and average over its three modes. At 2θ₁ the predicted scalar derivative has negligible weight while the transverse control has positive weight.

| Homes | 2θ₁ | Uniform derivative | Uniform fourth power | Triplet derivative | Triplet current |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 1.23359 | 0.05054 | 0 | <10⁻²⁸ | 0.03091 |
| 80 | 0.67660 | 0.01154 | 0 | <10⁻²⁸ | 0.00991 |
| 320 | 0.34543 | 0.00281 | 0 | <10⁻²⁸ | 0.00268 |
| 1,280 | 0.17353 | 0.00070 | 0 | <10⁻²⁸ | 0.00069 |

The odd-mode calculation is numerical. The uniform obstruction requires no parity assumption. Neither test measures the error of the [ordered continuum limit](LIMIT.md). That limit moves away from exceptional corners and grows a flat patch before shrinking the lattice spacing, removing smoothing and applying a long filter. Holding a whole-sphere mode fixed across refinements tests a different regime.

The [current conservation test](WARD.md) uses the actual opening readings from the active histories. It distinguishes the sign of the spatial current in a combined time comparison. This tests the divergence, which cannot supply the missing transverse weight.

Run `python -B -m model.candidate_laws.unison.channels.support` to repeat the control.
