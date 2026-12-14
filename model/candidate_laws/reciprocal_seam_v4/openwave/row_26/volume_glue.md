# When does one overlap volume fix the geometry?

If two reconstructions agree up to a **constant** positive factor in length, one matched nonzero p-volume fixes it by the p-th root of the ratio. This propagates along a connected graph of overlaps when the identifications agree around cycles. A varying conformal factor leaves more freedom. Even all seven stationary clocks, every causal comparison and the proper volumes of **all intersections** in the survey below leave opposite predictions for a local release.

[Input histories](../slice202/ranges.md) · [Supplied positions](../row_28/expansion.json) · [Construction](volume_glue.py) · [Receipt](volume_glue.json) · [Independent tests](test_volume_glue.py)

## Which records are fixed?

Use the seven receivers from observer 0 (C, 1597151118) through 1565594275 on Level 202 radius 13,952, release `20261203-electric-seams-v1`, seed 2026120202. The receipt pins the manifest and seven-history extract. Take **only the receiver-to-receiver order** and grant the first seven optical positions from the [static control](../row_28/optical_patch.md#one-possible-earlier-connection-changes-the-answer). For all 21 pairs the supplied distance lies strictly between the measured dependency threshold minus one and that threshold. Consequently unit clock intervals and simultaneous homes in this example reproduce those receiver comparisons. The further two report origins are excluded. The supplied chart would add one unwanted relation there. Neither the clocks nor the following volumes are physical measurements extracted from the journals.

Consider static reconstructions in central light-tick units

    ds² = Ω(X)² (−dt² + dX²),    Ω > 0.

Use fixed supported clock curves at the seven positions, with Ω = 1 there. Every proper interval on them stays fixed. The entire causal order, unparametrized light paths, local light angles and prompt echo times between the stations agree. Four of the positions are affinely independent, so optical ranges from them would locate a target uniquely in this chart. The signed x direction points from C toward 1597151119.

## Equal spatial and spacetime volumes

Grant each station its optical ball of radius one plus its dependency threshold from C, measured by ideal prompt radar. Compare proper spatial volumes on the static slice and proper four-volumes of the same stationary tubes between optical times 5000 and 5001. The required light round trips fit inside the nominated clock histories. A proper volume is a separate instrument input. The regions are defined by optical membership, which is held fixed under this change of metric.

Set P = (3/8,0,0), X = (x,y,z) and choose a smooth radial cutoff χ in [0,1], one through radius 1/16 and zero from 1/8. Put

    b(X) = χ(|X|) (x + |X|²),
    Ω_s = 1 + s [b(X) − b(X−P)] / 8,     s = ±1.

The two supports are disjoint and inside **every** ball. Only C lies on either support among the clocks, and b(0) = 0. Both factors differ from one by less than .02. Exchanging the two little balls by translation interchanges the profiles. Thus the integrals of Ω³ and Ω⁴ agree between the two signs on every intersection, as do the boundary areas away from the supports. This strengthens the [earlier stationary clock control](../../../reciprocal_seam/openwave/row_26/rim_capacity/README.md#give-the-causal-decoder-even-the-surveyed-radii) in the volume direction. It does not grant every proper radial distance.

The clocks may require different supporting accelerations. At C release a geodesic probe initially at rest and compare its initial displacement along the signed radar axis using C's proper clock. At Ω = 1 the spatial connection Γⁱ₀₀ is ∂ᵢΩ. The signed acceleration is −s/8. The conformal metric gives scalar curvature −6 ΔΩ/Ω³ and at C the rest Einstein contraction is −2 ΔΩ + |∇Ω|². Hence

| s | Release along x | Scalar curvature | Rest contraction |
|---|---:|---:|---:|
| +1 | −1/8 | −9/2 | −95/64 |
| −1 | +1/8 | +9/2 | 97/64 |

These are alternative geometric predictions given the designated records. They need not satisfy the [exterior equations](../row_27/exterior.md) or a common matter equation. The latter would be extra information.

## A finite split that can decide the sign

For w = 1/32, take |y|, |z| ≤ w and split |x| ≤ w at zero. Subtract the negative half's proper three-volume from the positive half's and divide by the optical half volume 4w³. Call this ΔV. Exact polynomial integration gives ΔV > .0117 for s = +1 and ΔV < −.0117 for s = −1.

More generally let F = Ω³, F(0) = 1, with Hessian operator norm bounded by L on the box. Averaging the two Taylor remainders costs at most Lw² since the mean of |X|² is w² on either half. For initial acceleration aₓ and error ε per normalized half,

    |ΔV_measured + 3w aₓ| ≤ Lw² + 2ε.

Both examples satisfy L ≤ 1. Even at ε = .002 the entire allowed range of readings resolves the sign. This is a requirement on a new local ruler, including the placement uncertainty of the split. It cannot be met merely by counting records.

## Arbitrary finite masks of one dimension

For any finite list of fixed finite-volume regions of a common dimension p, even overlapping causal diamonds for p = 4, write Ωᵖ = 1 + λh(X). Each equality to the original volume is one linear constraint on h, integration against the spatial projection of a finite measure. Add the seven point evaluations as constraints and any finite list of intersections. The fixed regions must retain their membership under the conformal change.

On smooth compactly supported functions, ∂ₓh(0) and Δh(0) are independent modulo all these constraints. A nonzero combination cannot equal a finite measure. Shrink a cutoff around the origin multiplying |X|², then x. Both test functions tend uniformly to zero while their respective derivative readings stay fixed. If the two derivative readings on the common kernel failed to span the plane, some combination would vanish there and hence factor through the finite constraint list, a contradiction. Choose h with both readings one and take λ small of either sign. All specified volumes are now fixed along the entire path, while the release and curvature change already at first order. This argument handles one power p at a time. The two translated profiles above demonstrate simultaneous agreement at two endpoints for the particular three- and four-volume survey.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.volume_glue"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_volume_glue"
~~~
