# What the unforced Arc records predict at latitude 30°

**2a · Observer measurements.** Home 0 and the last home compare the same active commitments after [delivery](../receive.py). This experiment uses all 20 [no-launch settlements](quiet.py). Every external impulse column is zero. Ordinary load transfers, measurement recoil and the thermal opening remain. The receiver checks the stop and compares the two active digests on every trial. Each level has four allocations. They use the seeds of the pulse experiment, so the two experiments cannot count as independent replications.

[Reader](fluctuation.py) · [Per-block estimates and receipt digests](fluctuation.json) · [Checks](test_fluctuation.py) · [Estimation argument](../CONVERGENCE.md) · [Conditional latitude rule](../LATITUDE.md)

### Result

The table gives inferred strengths at one bearing for two readings at +30°. Each ± is one standard deviation calculated under the finite instrument. The fourth column isolates the odd part at level 4. The last column gives the finite prediction for the full level-4 strength using the same block starts. The levels contain 45 and 300 complete blocks respectively.

| Degree | Level 3 | Level 4 | Level 4 odd part | Finite level 4 |
|---:|---:|---:|---:|---:|
| 0 | 0.717 ± 0.492 | 0.871 ± 0.301 | 0 by parity | 1.011 |
| 1 | 1.493 ± 0.908 | 1.795 ± 0.540 | 0.345 ± 0.318 | 2.021 |
| 2 | 2.122 ± 1.455 | 2.670 ± 0.866 | 1.206 ± 0.698 | 3.037 |
| 3 | 2.977 ± 1.802 | 3.649 ± 1.073 | 2.146 ± 0.945 | 4.052 |
| 4 | 4.030 ± 1.833 | 4.678 ± 1.087 | 2.675 ± 0.987 | 5.064 |

The five level-4 strengths lie within half a predicted standard deviation of the finite predictions. They share the same few input bands. Each of the nine adjacent-line residuals is negative at both levels, with magnitude below one predicted standard deviation apiece. A shared fluctuation in the uniform mode affects all these comparisons. The records offer limited discrimination of the two-channel relation.

At level 4, 130 of 300 uniform estimates and nine degree-one estimates were negative. Recalculating the final degree-four strength with the supplied +1 omitted gives 0.634. Removing the uniform band gives 1.428. Keeping meter noise in the power estimate gives 96.611. These sensitivity checks use the very same tape. They show the role of normalization and subtraction without independently establishing the ordering prescription. Reflecting the second proposed latitude changes the estimate to −0.673 ± 0.888. No new observation enters that prediction.

### Which measurements enter

Use the two largest levels separately to match the five complete angular groups supported by the earlier [pulse measurements](README.md). Levels 0 to 2 stay in the inventory. The short records and coarser angular groups there do not all resolve this comparison. On levels 3 and 4 the supplied [chart](../geometry.py) fixes the positive operator including the pin. Use [the projection](../bands.py) on each of its 25 lowest real directions. A block has 16 consecutive active writes. Set aside the first 32 for conditioning, then keep every complete disjoint block, with no choice based on power.

In each direction the opening uses the two signed seam reports averaged before projection and the opening pins. A rate and closing position complete each write. The [conditional filter](../../covariance.py) uses all reports **before** each block to forecast the opening mean. Within the block subtract its propagation with the observed transfers. No report of that block updates its own forecast. The next block uses the full filter again.

At fixed ballot and load history the pair contrasts deciding a spare are independent of their averages, imprecision in the other reports, thermal opening and recoil. The conditional covariance of a block depends on its start, direction and prescribed instrument. It is independent of earlier answers. Therefore the Gaussian residual blocks after this centering are independent on the ideal model, even though raw disjoint slices of the tape are correlated. Orthogonal modes have independent residuals. The stop determines how many blocks are available. It adds no field samples.

### From signed powers to line strengths

For mode j let k be its stiffness, h = s = 1/3 and w = √[k(1−h²k/4)]. The [generalized least squares reader](../../covariance.py) estimates the two normalized opening coordinates from the block, with added covariance N including meter recoil. From its fitted vector v take Q = ‖v‖² − tr N. The estimated positive-frequency power at degree ℓ is the sum over its 2ℓ+1 directions of

    (1 + Q) π R c₀ / (C Σᵢ areaᵢ w),   c₀ = √(3/2),   C = √3/2.

The +1 is the supplied canonical ordering correction. For the ideal conditional covariance G of the two normalized opening coordinates, E Q = tr G and Var Q = 2 tr[(G+N)²] by Gaussian pairing. The records determine v and Q. G and N are predictions. No negative estimate is clipped. The reader retains the number of negative block powers per band.

Construct the local square and fourth-power **covariances** through the angular product coefficients of the [two-channel transfer](../latitude.py). Use a different block for each factor in each ordered tuple of two or four input degrees. Average all such assignments without replacement. Each block is one sampling unit across all bands. Before this angular coupling there is no multiplication of raw rates. The result estimates the designated ordered positive part under Gaussian pairing and the assignment of one common power to each angular group. Thermal negative-frequency weight, anomalous correlations and anisotropy can change the full reading.

For reproducibility, take formal variables z indexed by the five input degrees and multiply one polynomial per block b,

    Π_b (1 + Σ_j z_j P_bj).

P is the signed band power. Read the coefficient indexed by a sorted tuple and divide it by the coefficient obtained with all P set to one. This gives exactly the distinct-block average, including repeated indices. Keep the required tuples and all their subtuples. Two independent checks compare this recurrence with the earlier ordered-tuple calculation and with a 256-outcome enumeration of heterogeneous block statistics.

**Uncertainty.** Let Dⱼ shift a coefficient vector by one index j. For an incoming coefficient mean m and covariance V and the next independent block with means μⱼ and variances vⱼ, set A = I + Σ μⱼ Dⱼ. Then

    m′ = A m
    V′ = A V Aᵀ + Σ vⱼ Dⱼ (V + mmᵀ) Dⱼᵀ.

This follows by conditioning on the old vector. Divide both covariance axes by the same deterministic assignment counts and propagate through the angular and latitude maps. The reported standard deviations are finite instrument predictions conditional on the observed load histories and the independent preparation model. They allow unequal opening covariances and common factors between estimates. They exclude errors in calibration or continuation. Fourth-order estimates need not have Gaussian tails.

### Conditional 3+1D interpretation

The measured quantities here are line strengths. Use the **assigned** optical spacing δ = h c₀/R per local active write and nominal phase (n+1)δ for degree n. No frequency or linewidth is inferred in this experiment. If one write is assigned a Planck time, the nominal angular frequency is (n+1)δ divided by that duration. Delivery and seal counts are separate. The finite spectrum can split. No impulse data are imported.

At the same bearing, denote by F the [regular radial function](../latitude.py) at +30° normalized by its equatorial value or angular derivative. Multiply each angular coefficient by F². The square gives the even part at degree n, the fourth power the odd part at degree n+1 for a common input row index n. Comparing +30° with itself gives their sum. Comparing +30° with −30° reverses the odd sign. At degree two the ℓ = 0 even term has F = 0 exactly. All entries are dimensionless in units of 1/(4π²R²) after the angular derivative conversion. Equal-direction ideal quiet strengths are n+1. The JSON also retains the adjacent-line test β − [(n+1)(n+2)−ℓ(ℓ+1)]α before radial continuation.

These are observer predictions for a specified covariance. No observer was placed at the proposed latitude. No lifetime, transported source or new particle species follows from a large or persistent coefficient.

### Replay

Supply the directory containing all 20 unforced folders with home.json, pass.npz and versions.npz. From the repository root the first command regenerates the saved result.

~~~sh
.venv/bin/python -B -m model.candidate_laws.unison.round_screen.spectra.fluctuation /path/to/natural
.venv/bin/python -B -m pytest -q -p no:cacheprovider model/candidate_laws/unison/round_screen/spectra/test_fluctuation.py
~~~
