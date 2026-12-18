# All corner pairs on one Arc settlement

**2a · Conditional field comparison.** On [series 4804](series.json), homes 0 and 1279 agree on 195 active commitments. They seal at their respective counts 243 and 239. Reconstruct the centered conditional law at active count 96, immediately before the large launch. Include all 25 graph modes through degree four. Over 412,164 ordered pairs of corners, the two projected Wick kernels differ from the corresponding ideal sums by **1.14% and 2.40%** in relative area-weighted RMS at Laplace lag one. These are numerical differences between two calibrated predictions.

[Code](pair.py) · [Receipts and full results](pair.json) · [Tests](test_pair.py) · [Conditional filter](quiet.py) · [Ideal identity](LATITUDE.md)

## Exactly what the record supplies

The received faces fix the incidence. The [round chart](geometry.py), pin, quadratic phase, Gaussian noise law and thermal opening variance 1.5 are supplied. Project the two position and one rate columns per commitment as in [bands](bands.py). Use the recorded transfers as forces. The first 96 commitments have no external impulse. The [filter](../covariance.py) predicts a conditional mean and symmetrized covariance for each independent mode. The subtraction depends on the readings. For example, the sum of squared normalized means divided by two in the uniform mode is 4.575. The centered covariance G depends on the calibration, graph and count alone. The comparison therefore cannot independently validate G. The [later 99 reports](quiet.json) test that forecast separately.

Let V be the matrix of orthonormal eigenvectors of the pinned stiffness in canonical corner coordinates. Group eigenvalues kⱼ by sorted ranks ℓ² to (ℓ+1)²−1. With h = 1/3, c = √(3/2), the free symmetric step rotates (√ωⱼ xⱼ, pⱼ/√ωⱼ) by phase θⱼ, where

    ωⱼ = √[kⱼ(1 − h²kⱼ/4)],   θⱼ = 2 asin(h√kⱼ/2),   Eⱼ = R θⱼ/(hc).

This follows by multiplying the two half kicks and the drift. The free rotation defines a frequency decomposition of the reconstruction at 96. No additional free steps or measured time are inserted in the history. Use each Eⱼ separately, including 3.477514 (3 modes), 3.485433 (4), 4.456487 (5), 4.456754 (4). The [large launch at corner 0](MODES.md) cannot calibrate the two quartets. Later differential probes are a different preparation.

## Finite ordered calculation

For centered, normalized quadratures Q,P and a = (Q+iP)/√2, set N = ⟨a†a⟩ = (tr G−1)/2 and M = ⟨aa⟩ = (G₁₁−G₂₂)/2 + i G₁₂. Ordering uses [Q,P] = i. With mᵢ the chart's lumped area in units C = √3/2, the field normalization is √(c/C) xᵢ/√mᵢ. Put Fᵢⱼ = Vᵢⱼ/√mᵢ and Lⱼ = 4πRc/(2Cωⱼ). In units 1/(4πR), select the positive-frequency term in the first slot paired with the opposite frequency in the second, separately on **each** elementary contraction. At s/R = 1 this gives

    Dℓ(i,k) = Σⱼ∈ℓ Fᵢⱼ Fₖⱼ Lⱼ (1+Nⱼ) exp(−Eⱼ).

The factor 1+N is fixed by ⟨aa†⟩. Selection precedes Wick multiplication. Filtering a composite only by its total energy would also allow mixed signs. At dimensionless arguments u−i/2 and u+i/2, the full finite contraction adds, inside the same sum, the terms

    Fᵢⱼ Fₖⱼ Lⱼ [Nⱼ exp(Eⱼ) + 2 Re(Mⱼ exp(−2iEⱼu))].

The JSON gives the full alternative at u = 0 and separate absolute bounds for any real midpoint u. For each bracket term replace it by its magnitude bound and take the largest diagonal entry of the resulting positive matrix. Cauchy-Schwarz bounds every entry. At degree four these bounds are 0.009915 and 0.021870, both appreciable beside the ideal peak exp(−4.5) = 0.011109. The full u = 0 summed Wick errors are smaller, 0.506% and 0.891%, with degree-three errors 7.50% and 3.61%. Such cancellation need not hold at another midpoint. No uniform high-frequency continuation bound follows.

Use centered conditional Wick subtraction and Gaussian pairing. Write D(t) = Σℓ t^ℓ Dℓ with a formal index t. At each pair take Aₙ = [tⁿ]D(t)² and Bₙ = 2[tⁿ]D(t)⁴ in units 1/(4π²R²) and 1/(4π²R⁴). Thus every ordered tuple with total label n ≤ 4 enters once, with its actual summed energy in the exponential. The labels group split lines. They do not assert exact integer energies. With x the dot product of chart directions, the targets are exp(−n−1) Uₙ(x) and exp(−n−2) U′ₙ₊₁(x) from [the cylinder identity](LATITUDE.md). No rotational averaging occurs before the products.

For wᵢ = mᵢ/Σmᵢ use RMS² = Σᵢₖ wᵢwₖ |errorᵢₖ|², including coincident pairs. Relative errors divide by the RMS of the corresponding target. The last row compares the two sums before taking norms.

| n | A max absolute | A RMS | A relative | B max absolute | B RMS | B relative |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | .004006 | .004006 | 1.09% | .005928 | .005928 | 2.19% |
| 1 | .003002 | .001691 | 1.08% | .008803 | .005019 | 2.18% |
| 2 | .002662 | .001095 | 1.78% | .009612 | .003852 | 2.57% |
| 3 | .002420 | .000773 | 3.26% | .009474 | .002900 | 3.37% |
| 4 | .002050 | .000519 | 5.76% | .008720 | .002118 | 4.67% |
| 0–4 | .014127 | .004861 | 1.14% | .042509 | .011804 | 2.40% |

Dropping only the two quartets without rescaling raises the line-4 errors to **52.71% and 29.82%**. This control demonstrates sensitivity to the calibrated modes missing from the large pulse.

## Conditional latitude prediction

Use bulk degree N = n for A and N = n+1 for B through N = 4. For either line keep graph degrees ℓ = n,n−2,… . For those columns write Hᵢⱼ = Vᵢⱼ/√wᵢ and W = diag(wᵢ). The angular coefficient matrix of a line K is HᵀW K W H. Multiply each column of H by its [regular latitude profile](latitude.py) normalized to equatorial value one for A and angular derivative one for B. Sandwich the coefficient matrix between H(ψ) and H(ψ′)ᵀ and sum. This keeps off-diagonal coefficients in the selected subspace. Opposite Wick orders have zero cross covariance. The largest discarded RMS per input line is 0.000114.

Compare all pairs to Σₙ₌₀⁴ exp(−n−1) Uₙ(x cosψ cosψ′ + sinψ sinψ′). The latitude profiles use the assigned degree and the supplied bulk equation. The exponential retains the graph energies.

| Latitudes | Mean at equal direction | Ideal | Max absolute, all pairs | Relative RMS |
|---|---:|---:|---:|---:|
| 0°, 30° | .75040 | .74032 | .01046 | 1.10% |
| 30°, 30° | .90904 | .89486 | .01454 | 1.31% |
| 30°, −30° | .48225 | .47816 | .00426 | 0.82% |

This finite prediction uses the ordered Gaussian reconstruction. No direct quantum detector, independent latitude reading, physical curvature selection, or bound on the infinite tail is implied. Run `python -B -m model.candidate_laws.unison.round_screen.pair` from the repository root. Tests independently check the ideal projection on an exact angular quadrature and the two complex-time arguments against ordered canonical quadratures.
