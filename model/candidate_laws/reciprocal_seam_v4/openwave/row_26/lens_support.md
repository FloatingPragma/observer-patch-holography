# Can a different assignment of the recorded cost rescue three overlapping balls?

**No assignment to subsets of these five holders can fit the proposed placement.** The two outside regions share only a holder also inside the middle region. Yet more than 1.08% of one ball's proper volume must lie in the outside intersection and beyond the middle ball. With the centres free to move, one altered assignment does reproduce the geometric fractions. Every contiguous group of two or more holders keeps its price in this control.

[Calculation](lens_support.py) · [Receipt](lens_support.json) · [Checks](test_lens_support.py) · [Contact test](lens_energy.md) · [Spatial survey](lens_ruler.md)

## 2a · Which comparison would change?

Number the [Level 4 holders](shared_relays.md) 291–290–481–483–480 as 1 through 5. Use the same simulated preparations, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Across the reference and full comparison all four [active contacts](live_source.md) show the same excess. In units of one triple's excess the four contributions are 1/2 each.

Let A=123, B=234, C=345. Try any additive assignment of costs to nonempty holder sets. Count a term in a region exactly when its entire support belongs to that region. The AC and ABC intersections both give the singleton 3. Their total costs must coincide, even with signed or many-holder terms. This conclusion assumes intersection of the physical regions corresponds to intersection of their holder sets. A spatial reader that can resolve part of 3 outside B would evade this assumption.

## 2b · A quantitative conflict in the shared geometry

Use the [equal-ball survey](lens_ruler.md#2b--the-spatial-calculation) with angular radius 0 ≤ b ≤ .95 and proper radius one. Require homogeneous positive excess density so proper volume fractions give energy fractions. Take centres 481, 290 and 480 for A, B and C, placing 481 on the rim of C. Thus the AC separation is one. If the first and third triples both use **481 as centre**, equal radii give coincident balls instead. The next bound does not apply to that alternative. Coincidence would require the entire energy in AC and the entire AB lens in ABC.

Require both adjacent fractions in [.495,.505]. Their separations are between .68 and .8 by monotonicity and the endpoint lens bounds. Write M for the midpoint of AC and r for the distance MB. Convexity gives r ≤ .8. In normal coordinates at M the metric is bounded above by the Euclidean metric since sin u ≤ u. Thus the average squared distance from B to A and C is at most r²+1/4, giving r>.46. The absolute cosine between MB and the AC axis is below .224. Indeed the spherical cosine law gives its numerator as the absolute difference of cosines of the two adjacent angular distances, at most (.8²−.68²)b²/2. The denominator 2 sin(b/2) sin(br) is at least 2·.48·.9·.46 b². Take limits at b=0.

Use a shell at distance t about M. Let X be the cosine toward A and φ the azimuth about this axis from the projection of the direction away from B. Its solid angle element is dX dφ. Take the following open strips.

| t interval | Maximum absolute X | Maximum absolute φ, radians |
|---|---:|---:|
| .64–.70 | .35 | .43 |
| .70–.75 | .25 | .79 |
| .75–.80 | .13 | .95 |
| .80–.84 | .05 | 1.05 |

For each row [u,v], x, y the larger squared distance to A or C is bounded above by v²+1/4+xv ≤ 1. The directional cosine away from B is at least

    q = .974 √(1−x²) (1−y²/2) − .224x > 0.

The cosine law bounds the cosine of angular distance to B above by cos((.46+u)b) + (1−q)·.46u b². Here the largest cosine is at the smallest r and t since both angular radii are below π/2 and q is positive. The second term is smaller than .83(.46+u−1)b², which in turn bounds cos b − cos((.46+u)b) from below by integration of sine. Thus each strip is outside B, also by the flat limit.

The spherical volume element on these strips exceeds .79 of its Euclidean value since sin(bt)/(bt) ≥ 1−.798²/6. The entire ball volume is at most its Euclidean value. Summing .79(v³−u³)xy/π gives **more than .0108** in AC outside B. The rational check rounds each square root down and uses π<22/7. If AC and ABC are reported equal, absolute errors .005 on each on a common normalization still exclude this prediction. For disjoint error bands between predictions, .0025 per reading suffices.

## A control with free placement

Put A and C equally far from B on opposite rays, at distance d fixed by F(b,d)=1/2. Here F is the [proper lens fraction](lens_ruler.md). Every point common to A and C lies within one radius of their midpoint B by geodesic convexity. Thus the triple fraction is exactly T=F(b,2d). Change the allocation as follows.

* Retain 1/2 on each of 12 and 45.
* Reduce 23 and 34 by T each.
* Assign T each to 3 and the joint support 24.

Each contiguous group containing at least two holders keeps its old price. A group containing 3 includes at least one adjacent contact, and the second addition enters exactly when both do. The whole price is two, the three triples each give one, the two adjacent intersections give 1/2, and AC and ABC give T. A separate reading on 3 alone or on 290 and 483 together without 481 could test the redistribution.

| Full-strength spatial calibration | d | T | Allowed T at exact adjacent halves |
|---|---:|---:|---:|
| Flat limit | .694593 | .125667 | fixed |
| Reciprocal, zero offset | .754833 | .105284 | .1035–.1071 |
| Linear curvature, zero offset | .771489 | .099252 | .0964–.1021 |

The intervals propagate the [measured slope range](lens_ruler.md) through monotonic lens bounds. They do not allow additional errors in the adjacent halves. Each row is a separate control with its own assignment. The table supplies neither a preferred allocation nor a measured length. In particular all three controls move AC away from the stated unit separation.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.lens_support"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_lens_support"
~~~
