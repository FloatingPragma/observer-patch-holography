# Both split frequencies appear in the same settlement

**2a · Arc 4804.** The [large clock launch](MODES.md) misses two four-dimensional angular groups. The later signed sends and replies excite both. Their rate histories distinguish each quartet's frequency from the neighboring frequency in the same angular band, including the small degree-four split. The dominant evidence comes from the reply direction. The inference uses the declared chart and monitor calibration.

[Reader](quartets.py) · [Numbers and receipt hashes](quartets.json) · [Tests](test_quartets.py) · [Preparation](SERIES_PLAN.md) · [Conditional pair kernels](PAIR.md)

## What the observers compared

Homes 0, 15 and 1279 receive the same active commitments and seal at their respective counts 243, 240 and 239. Take the 22 active writes 174–195. After count 173, home 0 sends +16,384 at corner 166 and −16,384 at 163, repeating after 177, 181, 185 and 189. Home 15 replies at writes 177, 181, 185, 189 and 193 with +1,048,576 at 415 and the negative at 408. The reader checks the signed drives in the delivered columns. The time coordinate is an active commitment, with supplied conversion E = Rθ/(hc) = 16.267694 θ, h = 1/3 and c = √(3/2).

Use the last four columns V within each of degrees 3 and 4 in the [sorted pinned operator](bands.py). The measured rate is the corner-rate row times V. Project the actual signed impulse onto V and add the measured seam transfers times the weighted gradient of V to get d at each write. Keep the same projection and force record in the frequency controls. This isolates a question about **temporal response given the spatial calibration**. The experiment does not discover the angular subspaces.

| Degree | Send norm | Reply norm | Cosine | Pulse rank | Clock launch norm |
|---:|---:|---:|---:|---:|---:|
| 3 | 508.63 | 37,724 | .98617 | 2 | <10⁻⁸ |
| 4 | 518.91 | 46,928 | .88257 | 2 | <10⁻⁷ |

The two pulse directions repeat. Their span has dimension two in each quartet. The four singular values of the projected pulse train are approximately (84,362, 188, 0, 0) and (104,939, 546, 0, 0). Small recorded seam forces can also have components outside the span. Below, the orthogonal complement refers to the two differential pulse directions.

## Fit the convolution first

For a momentum impulse the free symmetric update gives rate response

    r̂ₜ(θ) = Σⱼ≤ₜ dⱼ cos[(t−j+1/2)θ] / cos(θ/2).

At lag zero the gain is one. At lag one it is 1−h²k and subsequent lags satisfy the homogeneous recurrence with 2 cos θ = 2−h²k. Search 0 ≤ θ < π for the smallest squared error in all four rate columns with unit gain. This simple convolution leaves the unknown incoming motion and detector noise in the residual. The first fit uses writes 174–185, with the last ten rates held back. The forecast uses each actual drive as it arrives, including the adaptive replies. It tests the response to those drives. It does not predict the decision to reply.

| Degree | Chart E | First 12 fit | Held relative error | Held gain diagnostic | All 22 fit |
|---:|---:|---:|---:|---:|---:|
| 3 | 3.485433 | 3.485492 | .0266% | .999984 | 3.485505 |
| 4 | 4.456754 | 4.456673 | .0215% | .999898 | 4.456654 |

The gain diagnostic is the observed projection on the prediction divided by the prediction's squared norm. No gain correction enters the fits.

## Eliminate the incoming motion exactly

Write pₜ for the ideal midstep rate, rₜ = pₜ + νₜ for its report and xₜ for the position before that step. These symbols eliminate internal variables from a prediction using only r and d. On a quartet with common stiffness k, the two adjacent half kicks and the intervening drift of the [Arc instrument](../candidate.py) give

    xₜ₊₁ − xₜ = h pₜ + ξₜ
    pₜ₊₁ − pₜ = −hk xₜ₊₁ + dₜ₊₁ + ηₜ₊₁.

At s = 1/3 the independent noises ξ, η, ν have variances s/2, sk/2 and 1/(2s). For η, two independent position kicks each contribute sk/4, since the gradient including the [pin](law.py) has squared norm k. Orthogonal modes have independent noise. Thus for interior times

    H rₜ = rₜ₊₁ − 2 cos θ rₜ + rₜ₋₁
    H rₜ − (dₜ₊₁ − dₜ) = −hk ξₜ + ηₜ₊₁ − ηₜ + H νₜ.

This cancels **all** initial quadratures. It also cancels a drive chosen from earlier readings. With B the first-difference matrix on 21 values, the residual covariance is

    C = (hk)² s I/2 + sk BBᵀ/2 + HHᵀ/(2s).

For each trial θ, take k = 4 sin²(θ/2)/h² in both H and C. Whiten all 20 residuals per column and sum their squares. For a fixed true frequency under this calibrated model the result is χ² with 80 degrees of freedom. Survival to 195 is determined by the loads and independent comparator differences. Conditioning on the known allocation length preserves this noise law. The argument averages over possible detector decisions. Conditioning on five successful replies could change the distribution. The replay checks the archived pulse pattern for identity. Tail areas below are nominal diagnostics on a previously inspected run, without a trial-selection correction.

| Degree | Minimum near E | χ² at chart E | Other branch E | χ² at other branch | χ² at ℓ+1/2 |
|---:|---:|---:|---:|---:|---:|
| 3 | 3.485468 | 68.19 | 3.477514 | 69,199 | 228,744 |
| 4 | 4.456796 | 68.74 | 4.456487 | 142.01 | 1,452,381 |

For degree four the other branch has nominal upper tail 0.0000243. The two observed crossings of the 95th percentile near each minimum are (3.485289, 3.485647) and (4.456586, 4.457006). These are fixed-model score crossings. No χ² reference is assigned to the fitted minimum. The ideal round frequencies fail at this sensitivity on the finite chart.

Project onto the reply ray, the component of the send orthogonal to it, and the remaining two axes. At chart E the send component scores 9.51 and 16.60 on 20 residuals. Removing the sends from the force calculation raises these to 9,638 and 74,714. This directly detects the second pulse direction. At the neighboring frequencies those same scores are 8.86 and 16.57. The reply alone changes from 16.02 and 18.64 to 69,148 and 91.94. Thus the independent second direction by itself fails to resolve the small splits. The remaining two axes have measured rate norms 27.6 and 18.0 against predicted force responses of only 0.48 and 1.37.

## What symmetry extends

The [oriented face permutations](angular.py) around degree-five corners 0 and 1 preserve incidence, the local chordal areas, the edge weights and the pin. Hence both commute with the real canonical stiffness K. The signs of a transported edge coordinate follow its orientation. This symmetry concerns the linear response. One need not rotate the load tie decisions, addresses or realized feedback history to make this comparison.

For either pulse pair (i,j) take the five oriented images under rotation P about 0. The matrix with rows V[Pᵃi]−V[Pᵃj], a = 0,…,4, has four nonzero singular values for either group. For unit signed send and reply the smallest are respectively .00454 and .01458 at degree three, .01404 and .04945 at degree four. Thus rotating just one pair would span the isolated quartet. The permuted pairs are legal chart contacts. They would require rotated preparations for direct measurements.

There is a second check. Compress each rotation to the invariant quartet as M = VᵀPV. The linear map X ↦ (M₀X−XM₀, M₁X−XM₁) on four-by-four matrices has the identity in its kernel. In both groups the next singular value is .8740. Consequently any response **preserving this quartet and commuting with both rotations** acts there by a scalar. This includes a function of K. Rotation symmetry alone need not prevent mixing with equivalent representations outside the quartet.

The rank implications are exact linear algebra. The spectral checks here use floating point. The full eigensystem residual is 2.81×10⁻¹³ or less in Frobenius norm and the smallest separation from an outside stiffness is 7.98×10⁻⁵ or more. The largest observed rotation leakage is below 5×10⁻¹¹. For scale, if the exact quartet basis after alignment differs by at most 10⁻⁵ in operator norm, the orbit matrix changes by at most √10 × 10⁻⁵, and the stacked commutator by at most 4√2 × 10⁻⁵, using orthonormal bases. These margins preserve the ranks. No interval arithmetic certification is assumed.

This closes a frequency check for both previously unexcited groups on the same received history. The [positive pair calculation](PAIR.md) still assumes the ordered Gaussian law for the conditional powers. A driven rate measurement does not determine those quiet powers, the latitude equation or a physical de Sitter clock.

Run `python -B -m model.candidate_laws.unison.round_screen.quartets` from the repository root. [Tests](test_quartets.py) propagate independent disturbance columns through the actual half-step equations with feedback, check whitening and the cancellation of incoming motion, and replay the series.
