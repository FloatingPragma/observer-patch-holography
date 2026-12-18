# Reading angular differences in one settlement

**2a · Home 0 on seed 3804.** On six angular modes through degree two, every event on all **3,006** opening, rate and closing projections differs in probability by at most **0.09132** between Arc and the round wave instrument. The receiver needs one completed journal. It removes the fivefold average around the launch axis, losing the common response along with the large pulse. The [full pulse discrepancy](FIELD.md#a-direct-failure-on-the-launched-histories) remains.

[Reader](angular.py) · [Values and receipt hashes](angular.json) · [Tests](test_angular.py)

## A projection chosen from the addresses

Use each of the three 1,280-home settlements separately, matching the active commitments at homes 0 and 1279. At the first corner of home 0 the known source is a single momentum kick of 2¹⁸. There are five incident triangles. Send the lowest numbered neighbour to the next neighbour in the oriented fan, holding the launch corner fixed. The oriented triangle on each ordered side determines the image of its third corner. The reader propagates that rule and checks the entire finite permutation G, including G⁵ = I and preservation of every oriented face.

G fixes corners 0 and 3 and partitions the rest into 128 rings of five. The [chart](SURFACE.md) is invariant under G. In fact G preserves corner distances to each of the twelve exceptional vertices up to their permutation. The parent inner products, projected lengths, areas and edge weights therefore agree. Thus G commutes with K = BᵀB for the enlarged difference and pin matrix B. Signed edge reports must use the orientation of B.

Subtract the mean on each ring and discard the fixed corners. This applies the orthogonal projector

    P = I − (I + G + G² + G³ + G⁴)/5.

The reader constructs a real matrix Q of four orthonormal differences per ring, with QQᵀ = P. It diagonalizes (BQ)ᵀ(BQ) and lifts each eigenvector by Q. Every lifted vector v is zero at the launch corner by construction. Since K preserves the subspace, it is also a full eigenvector. The measured projections are exactly those of the [two instruments](FIELD.md#the-two-instruments), using Bv/√k and v. The projected launch is zero, without a fitted template or estimated gain. The noninvariant part of the actual repair force remains. A unit pulse at the adjacent corner has nonzero projection in the [control](test_angular.py).

On the round sphere a rotation by 2π/5 preserves harmonics of azimuthal index divisible by five. Through degree four it keeps only m = 0 in each degree. The complement has 2ℓ dimensions at degree ℓ. On each discrete chart the reader checks cumulative ranks 2, 6, 12 and 20 using gaps in the full ordered spectrum. The largest absolute entries of the commutator and modal equation residual are below 10⁻¹³. Identifying these groups by rank with the corresponding continuum harmonics and using the discrete detector gains remain supplied calibrations. No individual direction within a degenerate group is privileged in the reported sums.

## Conditional comparison

Keep the [same ideal Gaussian law and relative entropy calculation](FIELD.md#bound-for-every-decision-on-the-selected-reports). The thermal opening and the noises are isotropic in the canonical mode coordinates. Given the recorded allocation path, the retained modes are independent and obey the same scalar detector recursion. The exact round rotations have frequency c₀(ℓ+1/2)/R with c₀ = √(3/2) and h = 1/3 per active count. The two controls replace only this free evolution, either by using c₀√(ℓ(ℓ+1))/R or by freezing both shears. Both retain the same reports, pin gain, kicks and noise levels.

| Seed | Active counts | Reports through ℓ = 2 | TV bound through ℓ = 1 | TV bound through ℓ = 2 | TV bound through ℓ = 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1804 | 220 | 3,960 | 0.01051 | 0.11867 | 1 |
| 2804 | 98 | 1,764 | 0.00542 | 0.05707 | 0.63588 |
| 3804 | 167 | 3,006 | 0.00825 | 0.09132 | 1 |

The total variation bounds are rounded up. One gives no guarantee. For the first 32 counts through degree two the respective bounds are 0.02303, 0.02274 and 0.02286. The following full-duration scores use the same six modes. Positive values favor Arc over the indicated comparison.

| Seed | Expected log ratio vs round wave | Observed vs round wave | Observed vs no curvature term | Observed vs frozen |
| --- | ---: | ---: | ---: | ---: |
| 1804 | 0.02816 | −0.082 | 0.594 | 1,230.42 |
| 2804 | 0.00651 | −0.358 | 1.866 | 1,135.13 |
| 3804 | 0.01668 | −0.090 | 4.296 | 977.96 |

These are conditional numerical comparisons on inspected data. The frequency control tests removal of a term in the comparison dynamics with the pin detector held fixed. It does not select a physical curvature. Excluded reports include all fivefold means, in particular the uniform mode required by the [latitude calculation](LATITUDE.md). No probability bound here transfers to an experiment using those reports.

Run `python -B -m model.candidate_laws.unison.round_screen.angular` from the repository root.
