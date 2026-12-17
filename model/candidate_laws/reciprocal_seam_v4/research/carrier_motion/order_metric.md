# Which three comparisons distinguish the two volumes?

**2b · Consensus geometry.** Two suppliers have the same report by count 5474. The third still lacks it at 5475. This separates [two stationary flat descriptions](../../openwave/row_26/dimension_volume.md) of an earlier part of the record. A further absence at the distant receiver rejects the whole family, even when every clock may run at varying rates. Thus the larger example survives only the local comparison. The journals supply no physical volume or light calibration.

[Exact replay](order_metric.py) · [Witnesses and observations](order_metric.json) · [Independent checks](test_order_metric.py) · [Finite inequalities](OrderMetric.lean)

## The preparation and the withheld comparison

The Level 202 radius 13952 [seven histories](../../openwave/slice202/ranges.md) are from Reciprocal Seam v4, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. This reuses certified receipts. It is separate from the radius 3000 material-arm experiment. The 86,526 commits and the originating home X of 1510014976 are the baseline. Add the originating event Y of 1444937728 in stages. Its arrival counts were already published. This is a retrospective comparison.

| Receiver | Offset | First Y receipt |
|---|---:|---:|
| C, observer 0 | 1597151118 | 5475 |
| N₁ | 1597151106 | 5474 |
| N₂ | 1597151119 | 5476 |
| N₃ | 1597151113 | 5474 |
| B | 1565594273 | 9201 |
| B₁ | 1565594284 | 9200 |
| B₂ | 1565594275 | 9202 |

The local comparison includes the first four columns of the arrival vector, withholding all distant comparisons to Y. The report from 1451491328 separately repeats the seven differences 2050 counts earlier on each journal. A different originating event can have its own position and emission time.

## What the comparison forces

Supply the original family of stationary Euclidean positions, unit limiting speed and exact equivalence between dependency and flat causal comparability. Take the interval from C(5474) to C(5475) as unit. All other intervals can vary. In this family C is the origin, B is 3727.27 units along the first axis, and N₁, N₂ and N₃ are respectively u = (.530,.847,0), v = (.530,−.645,z) and w = (.530,−.645,−z). The fitted tetrahedron CBN₂N₃ has volume 801.36305 z.

Let U, M and W be chart readings at N₁(5474), N₂(5475) and N₃(5474). Subtract the common emission time. For each weight a in [0,1], convexity of distance and the triangle inequality give

    a(M−U) + (1−a)(M−W) < |au + (1−a)w − v|.

The strict sign comes from the absent report at N₂. Two paths bound the left side. Here ∥ means incomparable.

    C(5475) ∥ B₂(1747) → B₁(1749) → N₂(5475)
    N₃(5474) → B₁(9200) → B₂(9202) ∥ C(5474)

On each path the two dependency distances sum to more than 1.99946 + 3725.99826. The incomparable pair has distance below 3728.00207. Thus M exceeds C(5475) minus .00435 and W is below C(5474) plus .00435. N₁(5474) precedes C(5475) by at least .99915. Taking a = .224 gives a left side above .992084, hence **z > .5259**, or volume above 421.436827995 in these units. The .510 example fails. The .550 example passes. Omitting any one supplier comparison allows .510 while retaining every other local comparison, including all of C's. This proves minimality within the selected three bits.

If receiver clocks have equal units and simultaneous homes, the left side equals one. Minimizing over a gives altitude 2dz/√(d²+z²), d = 1.492, hence **z > .530686847632…**. This is sharp. Take Y far along the perpendicular (0,z,−d) from the midpoint of uw. Time its coincident arrivals at u,w a half altitude excess before 5474. The extra travel to v tends to the altitude, the extra to C lies eventually between .28 and .30. All receiver homes and X remain spacelike to Y, since the projection of X on this unit direction is below 1600 and X's assigned epoch is 3000. The receipt gives an exact finite witness at .530687. Shifting the seven epochs by (0,8,−26,8,−9,−9,−9)/10000 admits .5287 with all local comparisons unchanged.

## The distant check

B lacks Y at 9200. Set C(5474) to zero. Alternating dependencies between C and N₁ put C(0) before −5468 and C(12928) after 7454 × .99915. C(5472) and C(12928) are both incomparable to B₂(9200), hence C(5472) is later than −9. It precedes B(9200). For Y's epoch t and distances r,s,q to C,B,N₁ this gives

    t + 5468 < r,    0 < t + r ≤ 1,    t + s > 3727.27 − 9,    t + q ≤ .001.

Thus r > 2734 and s > r + 3717.27. Squaring forces Y's first coordinate below −.99r, hence its second below .15r. The distance to N₁ must exceed r + .001, impossible. This extends the [earlier placement check](../../openwave/row_26/moving_volume.md) to variable intervals. Other placements, moving receivers, curvature or causal possibilities without actual dependencies remain distinct alternatives.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m "$m.order_metric" | cmp - "$d/order_metric.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_order_metric.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/OrderMetric.lean")
~~~
