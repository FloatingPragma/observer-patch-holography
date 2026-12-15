# Can the same ruler turn both steady comparisons into spatial ranges?

**Each preparation admits a three-dimensional Euclidean fit separately. No common strictly monotone conversion of the pair readings to ranges works on both, even if the observers choose a common nonzero constant curvature.** A separate measurement of signed port directions gives the same planar chart for both preparations.

[All fifteen comparisons](mirror_ranges.json) · [Calculation](mirror_ranges.py) · [Exact checks](test_mirror_ranges.py) · [Changing curvature](curvature_sign.md)

## 2a · One terminal setting on both preparations

Use the [steady colour singlets](three_balance.md) on Level 4 of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Observers 288, 291, 290, 481, 483 and 480, numbered 0…5, count the A and B visits from release including waits. On fresh copies all six report their terminal letters in the same colour basis at matched counts. The archive fixes the contacts. The two coherent preparation procedures and detector alignment are supplied follow-ups.

On each pair form the odd rate q = 1−2 Pr(equal). The three mirror pairs are 05, 14 and 23. The other twelve pairs include every pair within either half. Evaluating the fifteen rates on the steady family gives

    mirrors     v = 1−2p,      other pairs    u = (1+p)/2,

where p is the half-guide determinant frequency. The calculation sums letter probabilities and the test checks each rate independently with swaps. Both ensembles are unchanged by each visit.

| Preparation | u | v | Required flat offset in squared range q + offset |
|---|---:|---:|---:|
| Balanced p=1/17 | 9/17 | 15/17 | −3/17 |
| Nearby p=1/9 | 5/9 | 7/9 | −1/3 |

## 2b · A held prediction using all six observers

Follow the [equal-stop spatial proposal](../row_27/spatial_echo.md), now with these two preparations. Suppose that, on the tested pairs, one strictly monotone function gives a positive shortest spatial distance d from u and D from v. Keep its calibration and the spatial curvature fixed across the two readings. These are hypotheses about matched events. The guide's calendar alone does not make them simultaneous events in a spatial slice.

In three Euclidean dimensions the three mirror difference vectors are mutually perpendicular, by subtracting the equal cross distances squared. Each midpoint difference is perpendicular to all three vectors, again by equality of the cross distances. Thus the midpoints coincide. The six points are a regular octahedron and **D²=2d²**. An increasing conversion makes D fall and d rise between preparations. A decreasing conversion already gives D smaller than d.

As a positive control put the three mirror pairs at opposite ends of three unit axes scaled by √((v−u)/2). This realizes all fifteen readings with squared ranges q+v−2u. The table shows why fitting this offset separately would lose the test.

For fixed nonzero sectional curvature K use the ordinary three-sphere or hyperbolic three-space, or a region with a common lift preserving these shortest geodesics. Write C(r) for cos(√K r) or cosh(√(−K) r), respectively. The ambient Gram matrix has diagonal one, mirror entries y=C(D) and other entries x=C(d). It has rank at most four. The mirror difference directions give eigenvalue 1−y three times, nonzero for distinct points. The two independent differences of mirror sums give 1+y−2x twice, so that eigenvalue must vanish. Consequently

    C(D) = 2 C(d) − 1.

Both distances must vary in the same direction since C is strictly monotone on the shortest-distance interval. The opposite measured changes rule this out. This argument allows any fixed curvature in that class. It does not test spatially varying metrics, different curvatures on the two runs or calibrations that depend on the pair or preparation.

### A finite error allowance for the flat affine test

Try squared range λq+μ, λ>0, and divide squared lengths by λ. Put b=μ/λ, a=u+b and c=v+b. Allow **each** equality frequency to differ from its table prediction by ε, independently. The nominal centred Gram matrix of the six positions has eigenvalues

    c/2 three times,       a−c/2 twice,       0 once.

Indeed the first subspace consists of mirror differences, the second of centred mirror sums. Centring the squared-range matrix on both sides and multiplying by −1/2 gives this Gram matrix. Each off-diagonal squared-range error is at most 2ε, so the Gram perturbation has operator norm at most 5ε by the maximum row sum before centring.

If the corrected distances are realizable then a≥−2ε and c/2≥1/9−ε on both runs. At ε=.005 this exceeds 5ε. To have rank at most three the remaining two eigenvalues must satisfy |a−c/2|≤5ε on each run. But the two nominal values of a−c/2 differ by **4/51**, larger than 10ε. This exclusion permits unequal deviations within each class of pairs. The unrestricted monotone and curved arguments above concern exact frequencies.

## A calibration independent of the source letters

The [signed port survey](triangle_area.md) uses calibrated pass differences against opposite filters on separate copies. It assigns the first two unit directions scalar product 1/√5 and the other two their reversed antipodes. The five directed links report (1,2), (1,2), (0,3), (2,1), (2,0). Assign each link one half of the difference between its outgoing and incoming directions. The exact Gram calculation gives spatial rank two, with squared triangle areas 0 on 012 and 1/20 on 345. Both overlapping middle triangles give 1/5. The test checks the archived ports and the booked projector calibration to 2×10⁻¹³.

These assigned areas cannot change with p at fixed calibration. In particular the repeated first increment makes 012 collinear even under a common linear recalibration. On the [balanced cut](three_balance.md) the logical entropy slope is +ln(8) per p, so any identification of its compensating term with η times proper area at fixed volume needs a slope −ln(8)/η. Neither fixed port triangle supplies it. The comparison does not identify a triangle with the full physical boundary, establish a nonzero proper volume or show that either preparation holds that volume fixed. An independent range or boundary survey sensitive to the source remains open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.mirror_ranges"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_mirror_ranges"
~~~
