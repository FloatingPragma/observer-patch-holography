# A clock comparison bounds the signed release along a path

**Two calibrated stationary clocks constrain a line integral of local accelerations.** In a static reconstruction every route between the two stations gives the same signed integral when the projection and length use the conventions below. A single release anywhere along it can give either sign.

[Seven threshold histories](../row_27/threshold_clock.md) · [Clock windows](path_clock.json) · [Rational calculation](path_clock.py) · [Controls](test_path_clock.py) · [Local volume split](volume_glue.md)

## What the histories supply

On the Level 202 radius 13,952 primary, C is observer 0 (1597151118) and B is 1565594273. The replay verifies the [threshold receipt](../row_27/threshold_clock.json) and its seven-receiver panel. The two directions give D = 3728. Use **the same J = 10224 intervals** from B's home to B(J) for both clock estimates. The other five stations are unnecessary for this particular bound.

Grant the [static optical interpretation](../row_27/threshold_clock.md#the-long-interval), with C's proper intervals equal to one, direct causal thresholds for both presence and absence, and no unaccounted waiting. Allow ε central ticks of slack on each original timing inequality. In C's optical time write B's entries as j + σⱼ. B(j) reaches C(j+D) but misses C(j+D−1). Thus for j = 0,J and optical distance d,

    D−1−ε < d + σⱼ ≤ D+ε.

Subtract these inequalities. At J, C(J−D) also reaches B(J) and C(J−D+1) misses it. Hence the same strip holds for d−σⱼ at J. Together they give

    |α−1| < (1+2ε)/J,     D−1−ε < d ≤ D+ε,

where α is B's mean optical increment. No common epoch or constant B increments are required. Without the misses these bounds need not hold.

## From a separately measured proper duration

Assume a twice continuously differentiable static metric N²(−dt² + dℓ_opt²), N(C) = 1, c = 1. Grant stationary observers whose clocks measure proper duration. Compare B's total elapsed proper time to J central intervals using a common calibrated unit. [Taking c6 as proper time](../row_27/common_time.md) sets the ratio to one by declaration. Denote the ratio by q > 0. The clock multiplier z and the ratio of local spatial proper volume per optical volume follow immediately,

    z = N(B) = q/α,      (dV/dV_opt)_B / (dV/dV_opt)_C = z³.

This concerns local densities on static slices. A finite overlap volume requires integration. The journals alone supply neither q nor a proper-volume survey.

Orient a smooth path from C to B with optical arclength λ. At each point release a probe from rest relative to a supported station. Use that station's local proper clock and ruler to infer the initial acceleration relative to the station. Let a be its signed component opposite the path's forward **proper unit** tangent. Assume geodesic free motion. The supported station has spatial acceleration grad ln N in the proper spatial metric, obtained from Γⁱₜₜ/N². At release the probe has the opposite relative acceleration. The proper tangent is the optical unit tangent divided by N, so

    a = N′/N² = −(1/N)′,      dℓ = N dλ,
    ∫ a dλ = 1 − α/q,        ∫ a dℓ = ln(q/α).

Both integrals vanish around any closed path. Disagreement between two calibrated routes would refute at least one hypothesis. These compare separate local releases. A travelling probe generally does not start at rest again at each station.

## Finite predictions and cancellations

For a measured q in a positive interval divide its lower endpoint by the upper α for the lower z, and conversely for the upper. Evaluate 1−1/z at both ends, then divide by the distance interval for the shortest path mean. The [receipt](path_clock.json) gives conservative rational enclosures, using 1−1/z ≤ ln z ≤ z−1 for the proper integral.

* For q = 1 and ε = 0, the absolute signed mean is below 1/(3727 × 10224) in inverse central light-tick lengths. If the lapse is monotone on the route, the integral of |a| over optical length is also below 1/10224. Over proper length the bound is −ln(1−1/10224).
* For q = 1 ± .00001 and ε = .01 the absolute signed mean remains below 2.95 × 10⁻⁸. For q = 1.00020 ± .00001 with the same timing slack the signed mean lies between 2.41 and 8.31 times 10⁻⁸, and the local volume factor ratio exceeds 1.00027.

These are illustrative calibrations. For a cancellation test take the [seven supplied positions](volume_glue.md), optical time j at every entry and x along the straight C–B segment of length d = 3727.005. On a neighbourhood of the survey use 1/N = 1 − (1−1/z)x/d with z = 1 or 1.00020. The signed acceleration along the segment is constant. Now add 64 t³(1−t)³/100 to **1/N** only for 1000 ≤ x ≤ 3000, where t = (x−1000)/2000. This twice continuously differentiable change misses every station, preserving all seven proper clocks and every optical path. At t = 1/4 and 3/4 the signed components are respectively below −.00001 and above +.00001. Both path integrals remain fixed. The test identifies neither an independently weighed source nor the inverse-square radial response of the [exterior calculation](../row_27/exterior.md).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.path_clock"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_path_clock"
~~~
