# Can the cap chart calibrate the echo direction?

**The middle return bisects the two reference directions at observer 346. On the cap sky it cannot bisect them anywhere in the receiving aperture.** No common rotation, reflection or distance scale repairs this difference.

[Pulse and calibration](triangle_echo.md) · [Existing cap sky](../row_26/cap_mix.md) · [Numbers](echo_sky.json) · [Calculation](echo_sky.py) · [Independent checks](test_echo_sky.py)

## A held comparison without aiming the chart

Use the same simulated follow-ups on Level 3, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Observer 346 sends on face 127 and reads the response at its three local ports. Observer 84 places the mirror on 39 or 41 for calibration and on 40 for the separate comparison. Keep the registered unit springs. Neither the chart nor its angular metric uses the middle return. This checks existing records retrospectively.

Normalize each face's three lowest nonconstant area-scaled mode entries to a unit vector as in the entropy study. **Test** a round sky with direct shortest arcs, placing the target at its mirror face and the receiver at a common point in its spherical aperture. At receiver x and target a use the tangent direction of a − (a·x)x. Compare only angle differences with the first electric responses, using the same local metric for all three returns.

| Comparison in degrees | 39 to 40 | 40 to 41 | 39 to 41 |
|---|---:|---:|---:|
| Measured in the electric aperture | 30 | 30 | 60 |
| Sky at the normalized mean of faces 126–128 | 31.328 | 12.707 | 44.035 |
| Sky at launch face 127 | 32.366 | 22.243 | 54.609 |

## Moving the receiver cannot restore the bisector

Write rᵢ for the three aperture vectors. Put v = Σ tᵢrᵢ for any nonnegative weights summing to one and x = v/|v|. For target pair a,b define

    nᵢ = |rᵢ·(a×b)|,
    Dᵢⱼ = (a·b)(rᵢ·rⱼ) − [(rᵢ·a)(rⱼ·b)+(rᵢ·b)(rⱼ·a)]/2.

Use n,D for 39 to 40 and m,E for 40 to 41. All triple products have the same sign before taking absolute values. All D and E entries exceed .05. The angles are acute, and the first tangent is |v|(t·n)/(tᵀDt) by projection. The second has m,E in place of n,D.

For every i,j,k the sum over the three cyclic orderings of **nᵢ Eⱼₖ − 1.5 mᵢ Dⱼₖ** exceeds .000220. Multiply by tᵢtⱼtₖ and sum. The first tangent must therefore exceed **1.5 times** the second. On the detector the ratio is one. Even allowing .0044 radians for the middle direction and .000055 per reference as in the pulse test, the ratio stays below 1.03.

This finite sign test uses the computed directions. Allow Euclidean error 10⁻⁶ per unit vector after a common alignment. Each triple product changes by at most 3 times this error and each D or E by at most 8 times it. With |Dᵢⱼ|,|Eᵢⱼ| ≤ 2 the cyclic sum changes by at most 105 times the error, leaving the sign strict. The smallest absolute triple product exceeds .00094. A separate generalized eigenproblem with the area weights, then spherical cosine law, reproduces both rows. This is a numerical tolerance on the specified chart, without a claim of angular accuracy in physical space.

## A timing control

The first response counts for 39,40,41 are 2,4,2. At the centroid the angular ranges are .266971, .384933, .243404 radians. Dividing by the first gives 1, 1.442, .912, compared with 1,2,1 in counts. Suppose a common conversion k in counts per one-way radian, zero additional delay, and rounding only at final reception. Each count b and range d requires b−1 < 2kd ≤ b. Together the centroid observations require k > 3.896 and k < 3.746.

On face 127 the three ranges are .186938, .340403, .224777. Now 4.407 through 4.448 all pass. This is a consistency control for those three first arrivals alone. A [later response at another port](late_face.md) tests extending the same conversion.

The failure concerns identifying an electric response direction with a direct sky bearing. The three targets are ports of the same owner. Launch interference, a finite aperture, a different propagation metric or a detector that distorts angles can change the comparison. No deflection by gravity follows from this mismatch. The conversion to a proper clock and an independently surveyed light direction remains open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.echo_sky"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_echo_sky"
~~~
