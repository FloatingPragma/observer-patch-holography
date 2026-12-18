# Which angular modes did the pulse measure?

**2a · Receiver 0.** The large launch measures one direction in each of five angular groups. An ordinary Legendre test on the received corner rates recovers nearly the same frequencies without computing graph eigenvectors. Its largest relative error on the held rates is 0.991%. Two four-dimensional groups receive negligible launch power. The pulse cannot calibrate their frequencies independently.

[Reader](modes.py) · [Numbers and receipt digests](modes.json) · [Checks](test_modes.py) · [Original band calculation](bands.py)

## Two readings of the same rates

For the three 1,280-home histories, seeds 1804, 2804 and 3804, the first and last homes agree on the active commitments. Each reports one impulse of 2¹⁸ at corner a = 0. Use the recorded rates in all active passes. The [chart](geometry.py) supplies unit directions uᵢ, normalized corner areas wᵢ with sum one, a radius R and a choice of one edge as length unit. Write pₜ for the vector of raw corner rate readings at active count t. These comparisons use no simulated oscillator path.

For degree ℓ, take the 2ℓ+1 columns V of the normalized pinned operator in rank positions ℓ² through (ℓ+1)²−1, starting at zero. The first angular test uses r = VVᵀeₐ. The second uses rᵢ = √wᵢ Pℓ(uᵢ·uₐ) on **all** corners, with Pℓ(1) = 1. It uses no spectral filtering before the fit. In both cases read pₜᵀr divided by the launch amplitude times rₐ. Fit one cosine of phase θ(t−1/2) with free amplitude on counts 1–64, then score every remaining rate without refitting. The error is the norm of the residual divided by the norm of the held signal. Frequencies below are θR/(h√(3/2)) with h = 1/3. The conversion is supplied.

| ℓ | Mean graph reading | Mean Legendre reading | Worst held error, graph | Worst held error, Legendre |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.500036 | 0.500036 | 0.0275% | 0.0275% |
| 1 | 1.500531 | 1.500530 | 0.0165% | 0.0722% |
| 2 | 2.495548 | 2.495625 | 0.0154% | 0.2762% |
| 3 | 3.477524 | 3.477743 | 0.0252% | 0.5304% |
| 4 | 4.456450 | 4.456501 | 0.0391% | 0.9902% |

Errors are rounded up. The first rate within each graph group has squared cosine above 0.9999999 with the launch direction. This measures alignment on one large controlled preparation. Angular isotropy of the quiet fluctuations is a separate question.

## What the launch can excite

The chart predicts eigenphase θⱼ = 2 asin(h√kⱼ/2). Group eigenvalues separated by more than 10⁻⁸. For a group of columns Vⱼ the fraction of squared input norm is ‖Vⱼᵀeₐ‖². Within a degree, divide these fractions by their sum. In the homogeneous response the normalized rate is the corresponding weighted sum of cos[θⱼ(t−1/2)]/cos(θⱼ/2), by the two half kicks and drift. The other recorded forces and noise also enter the measured rates.

| ℓ | Input fraction | Multiplicities | Predicted frequencies by group | Fraction in the second group |
| ---: | ---: | ---: | --- | ---: |
| 0 | 0.000904 | 1 | 0.500020 | — |
| 1 | 0.002703 | 3 | 1.500530 | — |
| 2 | 0.004484 | 5 | 2.495541 | — |
| 3 | 0.006165 | 3 + 4 | 3.477514, 3.485433 | <10⁻²⁰ |
| 4 | 0.007733 | 5 + 4 | 4.456487, 4.456754 | <10⁻²⁰ |

These are calculations from the supplied operator and launch address. Together the five degrees receive **2.199%** of the squared input norm. Rotation about the source preserves the impulse. The [fivefold complement](ANGULAR.md) has zero projection onto it. Within an exactly degenerate group the impulse excites only its projection vector, regardless of basis. Consequently the degree-three and degree-four measured tones follow the first branches. The [latitude energy errors](LATITUDE.md#what-the-finite-reader-computes) use one measured frequency per degree. They do not include the other branches, whose predicted offsets from the excited branches are 0.00792 and 0.00027.

## Angular calibration and finite products

Put d = 2ℓ+1 and M = VVᵀ. The addition formula for ordinary spherical harmonics gives the sampled matrix Tᵢⱼ = d√(wᵢwⱼ) Pℓ(uᵢ·uⱼ). The finite area weights need not make T an orthogonal projector. Measure both ‖T−M‖_F/√d and the largest principal sine ‖(I−UUᵀ)V‖₂ after orthonormalizing the sampled span to U. For a pointwise test compare Kℓ(i,j) = Mᵢⱼ/[d√(wᵢwⱼ)] to Pℓ(uᵢ·uⱼ).

| ℓ | Relative matrix error | Largest principal sine | Largest pointwise error |
| ---: | ---: | ---: | ---: |
| 0 | <10⁻¹² | <10⁻¹² | <10⁻¹² |
| 1 | 0.000364 | 0.000257 | 0.00274 |
| 2 | 0.001740 | 0.001230 | 0.00760 |
| 3 | 0.005152 | 0.003574 | 0.02528 |
| 4 | 0.009915 | 0.008568 | 0.04907 |

For each ordered product of elementary degrees, replace the Legendre product coefficient at output degree ℓ by

    d Σᵢⱼ wᵢ wⱼ Kℓ(i,j) ∏ₐ K_{ℓₐ}(i,j).

This extracts the graph coefficient since the Kℓ are mutually orthogonal for those weights and have squared norm 1/d. Keep the [same signed estimates](bands.json) and products of distinct blocks at each assigned index. With equal power per mode inside each degree, the largest change in any of the nine fourth-power minus predicted residuals is **0.000330**. This tests the angular substitution alone. It supplies no bound on other output degrees, branch frequency errors or unequal directional powers.

For a sensitivity control preserve the trace of each input kernel but concentrate it on its single launch direction. Replace Kℓ(i,j) inside the product by Kℓ(i,a) Kℓ(j,a) divided by Σᵥ wᵥ Kℓ(v,a)². Keep the output projections fixed. The residual at index (4,2) changes by **41.95**. This artificial redistribution tests what a scalar trace leaves undetermined. It is no claim about a realizable alternative quantum vacuum. Independent comparisons of directional covariance or a proof of isotropy would be needed to infer the full angular law from those traces alone.

Run `python -B -m model.candidate_laws.unison.round_screen.modes` from the repository root.
