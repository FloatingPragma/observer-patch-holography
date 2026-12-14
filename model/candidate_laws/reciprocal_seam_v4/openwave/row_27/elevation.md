# Do all six stations fit a common geometry?

**Yes, if the central ring measures only azimuth.** One flat three-dimensional example fits all 15 round-trip bins in both directions and the marks 64 counts apart. It needs a large tilt. A second example fits in a plane if the angular scale can be distorted asymmetrically. The comparison isolates a measurement still missing from this detector.

[What changes with two more stations](four_clocks.md) · [Records and two controls](elevation.json) · [Construction](elevation.py) · [Independent checks including the pulse replay](test_elevation.py) · [Five beacons](centre_beacons.md)

## What is shared

Use the same five signed beacons and six radar stations on Level 3, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The centre is face 127 at observer 346 with its six neighbouring seam readings. The [local energy comparison](front_current.md) gives one angle on a detector ring. Each station times its own returns. The first flat test took differences of these angles as the full angular separations of the rays. That interpretation fails on two pairs.

Keep the same direct static propagation and prompt reflection assumptions and reception bins (n−1,n]. In each example take equal constant rates on all six clocks and speed one. Measured emission and reception **intervals** then agree automatically along a fixed route. No comparison needs a shared clock zero. Each example uses one placement for every comparison. The parameters were selected after inspecting the timings. They are compatibility witnesses, with no claim that these are the actual positions or that the examples reproduce pulse amplitudes.

## Allow a direction out of the detector plane

| Face | Owner | Measured ring angle | Supplied elevation | Twice optical radius |
|---|---:|---:|---:|---:|
| 115 | 325 | −60° | 10° | 3.7 |
| 45 | 105 | −30° | 22° | 3.1 |
| 47 | 104 | 0° | 49° | 3.1 |
| 40 | 84 | 30° | 37° | 3.9 |
| 7 | 87 | 60° | 57° | 3.1 |

Place each station at the given radius along (cos e cos φ, cos e sin φ, sin e) with elevation e and measured azimuth φ. Twice each Euclidean distance lies inside the recorded bin by over .0849 ticks. In particular 47–7 takes 1.903 and 45–7 takes 3.631. The corresponding two- and four-count records no longer conflict. Reflecting all elevations also works.

## A prediction for any such flat interpretation

Keep the [timing allowances](centre_beacons.md#a-necessary-condition-before-reading-the-other-links), even allowing the individual rates to vary between 63/65 and 65/63 in central units. Faces 47 and 7 return to one another in two counts. Their central round trips a,b exceed three. For actual angular separation γ and cross duration T,

    36 sin²(γ/2) ≤ (a−b)² + 4ab sin²(γ/2) = T² ≤ (2·65/63)².

Thus γ < 40.232°. Their azimuth difference p is 60° within .000146 radians. For signed elevations e,f between −90° and 90°,

    sin²(γ/2) = sin²((e−f)/2) cos²(p/2) + cos²((e+f)/2) sin²(p/2).

The magnitude of their mean elevation must exceed **46.53°**. Also the component of one unit ray normal to the vertical plane of the other has magnitude cos e sin p and cannot exceed sin γ. Interchange the two. **Both elevations must exceed 41.76° in magnitude and share a sign.** An independent upper bound below that threshold at just one of these two directions would exclude every such flat direct interpretation at the stated resolution. No elevation is measured by the ring alone.

## Change the angular calibration instead

A planar control places the centre at (0,0) and the five faces in table order at

    (7,−14)/8, (10,−7)/8, (13,0)/8, (14,5)/8, (10,7)/8.

Their bearings increase strictly. A monotone interpolation through them preserves order, but abandons the calibrated 60° steps. For each pair, 16 times the squared round-trip duration is the integer squared separation of the numerators. All 15 pass their bins with margin above .051 ticks.

Even a planar rescaling symmetric about 47 cannot do this if it assigns equal separations to 115–47 and 47–7. The second link requires sin(γ/2) ≤ 65/189. For the same angle on the first, the maximum duration over central round trips in [3,4] occurs at a corner. It is at most max(8 sin(γ/2), √(1+48 sin²(γ/2))) < 2.76. Its four-count bin requires more than 189/65. The asymmetric calibration is an extra assumption.

The clocks and angles therefore constrain how one could glue these observations together. They do not select a spatial metric, identify a source or show a change in light travel caused by matter. The [area comparison](../row_26/area_ratio.md) needs independently surveyed directions on the source preparation. A fit to these separate field trials cannot supply them.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.elevation"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_elevation"
~~~
