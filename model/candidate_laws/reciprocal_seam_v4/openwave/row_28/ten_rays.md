# What can ten paired comparisons reconstruct?

**Ten pairs of timelike probes recover all ten entries of a symmetric interval form for the specified scalar prescription.** Four of the pairs also determine how the gain changes. The remaining six check that prediction. A different gain with exactly the same directional delays fails the check on the metric. The open question is which prescription an independent field detector and physical clocks select.

[Readings](ten_rays.json) · [Calculation](ten_rays.py) · [Checks](test_ten_rays.py) · [Precision needed](ray_precision.md) · [Scalar action and geometry](affine_patch.md)

## 2a · What do the six homes record?

Use the [same six homes and three neutral slots](../row_26/neutral_collision.md) in Level 202 group 4077605815, radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are follow-ups with supplied launches, exterior, bookings and field settings. The recorded inputs to the inference are charge frequencies, exchange signs on independent copies and [action per continuing record](../row_26/member_duration.md). The ten directions specify changes of preparation. They do not place ten observers at chart positions.

For X=(m,r), prepare K=(mI+r·σ)/2 on the two difference modes Q and put the remaining probability on the uniform mode s. Thus ρ=QKQ†+(1−m)ss†. All probes are strictly interior. Take the reference X₀=(.5,0,0,0) and, for each u=(1,z), prepare X₊ and X₋ at X₀ ± e u with e=.2. The ten choices of z are

* zero,
* ±eᵢ/2 for each of the three spatial unit vectors,
* (eᵢ+eⱼ)/2 for each i<j.

For two launches X,Y the single-copy odd frequencies give the differences p,q of the diagonal entries of K and the difference b of the real off-diagonal entries. The [paired signs](../row_26/neutral_collision.md) give J(X,Y)=2 Im K₁₂(X) Im K₁₂(Y). Form

    c² = [J(X,X)+J(Y,Y)−2J(X,Y)]/2,
    S(X,Y) = −4(pq−b²−c²) = −4 det(Kₓ−Kᵧ).

This is a signed comparison of readings. Two opposite pure imaginary contrasts with the same real entries would look identical to the single-copy instrument. Including the paired signs gives S=1.44 on the control. S is negative on each of the twenty reference pairs.

## 2b · The finite reconstruction

Use the delayed action excess A on fresh copies. Compute W₊ and W₋ as A(X₀)A(X±)/S(X₀,X±). The separate forecast uses the three sharp calibration means and the 32-point angular integral in the [scalar prescription](affine_patch.md). All forty comparisons over the two fields agree within 10⁻⁶. This checks a way of calculating W from two sets of measurements. Both sides use the stipulated scalar relation. Neither records a propagating field covariance.

With the common interval standard L=1, affine gain cancels the finite step exactly in both combinations.

    2 / [e²(W₊+W₋)] = g(u,u),
    (W₊−W₋) / [e(W₊+W₋)] = d(log A)(u).

Indeed S(X₀,X±)=e²η(u,u) and A(X±)=A(X₀)±e dA(u). The temporal probe fixes g₀₀. Differences and sums of the opposite axial probes give g₀ᵢ and gᵢᵢ. Joint probes then give the three gᵢⱼ. The [explicit inverse and error bounds](ray_precision.md) allow off-diagonal terms. Four slopes determine d(log A), with residual below 10⁻⁹ on the other six at full simulation precision.

| Incoming field | Recovered diagonal of g | −g⁻¹(d log A,d log A) |
|---|---|---:|
| 0 | 36.180671 × (−1,1,1,1) | .04392299 |
| −1 | 33.346114 × (−1,1,1,1) | .04972606 |

Off-diagonal magnitudes are below 10⁻⁷. The contractions agree with the two independently calibrated price products within 10⁻⁷. They equal sectional curvature **on the affine scalar construction**. Multiplying A by 1+|r|² keeps the central gain and the same delay support. It gives −g₁₁/g₀₀ = 104/101 instead of 1. The slopes alone miss this change. A full interval measurement can distinguish it.

## What whole area would this predict at fixed volume?

Take the totally geodesic spacelike slice through the reference initially tangent to δm=0. Its intrinsic curvature is D, the sectional curvature just calculated. A slice of constant m through the patch would answer a different question. Hold proper three-volume V=4π/3 in the same units on each panel. For a geodesic ball of proper radius ℓ, set χ=√D ℓ. Then

    V = 2π(χ−sin χ cos χ)/D^(3/2),     area = 4π sin²χ/D.

The area drops as D rises. At a fixed areal radius r the volume integral of 4πu²/√(1−Du²) from 0 to r increases with D. Hence the required r decreases at fixed V on this branch.

| Field | Whole boundary area predicted | With 10⁻⁴ error per sharp calibration mean |
|---|---:|---:|
| 0 | 12.455561 | [12.454798, 12.456324] |
| −1 | 12.440858 | [12.440062, 12.441653] |

These conservative rounded intervals propagate only the three sharp action errors within the affine prescription. The [separate sign and gain analysis](ray_precision.md) treats errors in the ten-pair inversion.

**Domain check.** The entire ball fits in the launch chart. Write A(X)=h·X, U=(0,n) with |n|=1, C=cos χ, T=sin χ/√D, B=C−T h·U. Along each unit radial geodesic,

    X(ℓ)=X₀+A(X₀)[T U−(1−C)η⁻¹h/D]/B.

The geodesic equation gives B=A(X₀)/A(X), B″=−DB and [B(X−X₀)]″=−A(X₀)η⁻¹h−DB(X−X₀), with initial velocity A(X₀)U. Both nominal radii are below 1.02. With D<.051, |h_spatial|<.267, h₀<.348 and A(X₀)<.174, B>.69, .5≤m<.55 and |r|<.30 throughout.

This **compares two settings of the incoming field**. It does not vary a localized source at fixed calibration. There is no separate reading of whole proper area, entropy stationarity or common stress in this calculation. Recovering those readings on the same physical region remains necessary for the [gravity implication](../GRAVITY_PLAN.md). The computed area change gives no defect mass.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -m "$m.ten_rays"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_ten_rays" "$m.test_ray_precision"
~~~
