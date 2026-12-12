# Can an electric ruler measure one sky pixel?

**The proposed optical ruler has the wrong shape for both tested maps.** The mismatch persists with an arbitrary area calibration and any rotation. In the group of 412 reporters the inferred area is 1.63234224 squared light ticks per owner, close numerically to the proposed 1.63096824 Planck areas. Even with a free conversion between those units, at least one directional length would have to change by more than **3.10%** to give the equal-area chart. This comparison concerns one interpretation of a finite electric response.

[Signed readings and bounds](record.json) · [Reader](read.py) · [Angular intervals](sky.py) · [Controls](test_read.py) · [Two maps](../README.md)

## The comparison at observer 0

The [existing aperture experiment](../../../../light_area/collective/AREA.md) gives a two-dimensional metric from the least electric cost of sustaining a mean variation in each direction. Test whether that **one homogeneous metric** also measures the three corner separations of observer 0's sky triangle. Use each of the twelve existing groups in turn. Permit a separate rotation, handedness and common positive scale for each group. Keep the three slot directions and their relative calibration. This tests local shape without assuming that elapsed time per comparison is known.

On the smallest group one launch and two subsequent comparisons determine the response coefficients for all eight faces. On matched copies move one colour from 1597151106 to observer 0 (1597151118) or leave it parked. The three balancing addresses and 18 reporting owners are in the receipt. Use the [signed transfer decoder](../../../../light_area/collective/single.py) on the eight rims. The change on 1597150785–1597150796 after one free comparison is −1/9. Two faces contribute at launch and the other six have nonzero sums one count later. The smallest absolute first sum is 1/45. The inferred coefficients in local face order are

    1/9, 1/9, 1/9, 1/18, 1/18, 1/45, 1/27, 1/18.

Each times its corner count is 2/3. Doubling the weight of face 7 leaves **all** readings through count one unchanged. At count two the 1597150788–1597150832 change falls from 1/810 to 1/1620. Absolute errors below 1/3240 on that difference distinguish the two. For this launch and independently variable weights, fewer comparisons cannot recover all eight. The full set of coefficients tests the area convention. The shape alone needs only the relative electric costs and the common scalar response hypothesis.

The release is `20261203-electric-seams-v1`. The [receipt](record.json) includes both Level 202 manifest hashes, port digest and the earlier response receipt hash. The geometry and enrolments are archived. The launch, signed means and weight change are simulated comparisons. The [c2, c3 and c6 choices](../../../../../../SPEC.md#declared-construction) supply the corner rule, one field step per comparison, and the record count at each named reader. The [c4 action comparison](../../../../action_area/README.md) supplies the cost convention. No individual hand is calibrated in Planck times here.

## What shape does the electric response require?

Carry the three signed rows (1,0), (0,1), (−1,−1) from observer 0 using the [checked slot transport](../../../../light_area/collective/measure.py). Call the stacked rows B and let H = BᵀB/N = [[2,1],[1,2]] over N reporters. Set a declined slot to zero. Currents have opposite signs on a shared seam and sum to zero at each owner. For orthogonal projection Π onto allowed currents set C = Bᵀ Π B/N. At fixed mean g = H⁻¹ Bᵀe/N the minimum of ‖e‖²/N is gᵀ H C⁻¹ H g.

For the first group the reader computes C twice by rational elimination. In the first calculation it permits only signed sums of the eight full rim circulations. In the second it allows **every** locally conserved current, even if the current cannot continue outside. The projection increases in matrix order when enlarged. The answers agree, hence every intermediate completion gives

    C = [[682589, 249730], [249730, 556100]] / 580728.
    det C = 273125/290364.

Use the same homogeneous Maxwell interpretation as the [area calculation](../../../../light_area/collective/AREA.md#which-metric-would-reproduce-these-costs). In squared light ticks the inverse metric is H C⁻¹ H/9. Thus the length metric is M = 9 H⁻¹ C H⁻¹ and the area per triangle is √det M / 2. This inversion uses the projected cost and uniform magnetic density in each assigned region. It supplies no propagation theorem for the averages. For the other groups the reader regenerates both rational matrix bounds and checks their archived values.

A free common length factor cancels in the ratio s of largest to smallest principal stretch relative to an equilateral reference with the same slot coordinates. Its squared value is the ratio of the two ordered eigenvalues of H⁻¹ᐟ² C H⁻¹ᐟ², since the equilateral metric is proportional to H⁻¹. These eigenvalues have sum 2(C₁₁−C₁₂+C₂₂)/3 and product det C/3. Both are monotone under the matrix bounds. Outward integer square roots therefore enclose s even when the two projections differ.

## Independent prediction from the corners

For two sharp colour reports with unit vectors n and m the odd exchange probability conditioned on both is (1−n·m)/4. Eight times that probability gives squared chord length. Use the three corners of observer 0's triangle under each [sky map](../README.md). For squared separations a,b,c the two successive edge vectors have Gram determinant D = ab−(c−a−b)²/4. An equilateral reference then gives

    d = (a+b+c)²/(12D) − 1,       s = √(1+d) + √d.

Indeed the measured Gram matrix times H has trace a+b+c and determinant 3D. The expression is symmetric in the three edges. A permutation of slots or a common change in their scale leaves the prediction fixed.

The [interval calculation](sky.py) decodes all 202 digits. On the equal-area chart it brackets each azimuth by checking opposite signs of the strictly increasing residual. It bounds chord and great-circle distances separately. Both give the same following intervals to the precision shown. The comparison uses shortest corner separations, even when the boundary curves bend. These tiny angles are calculated predictions of the two assigned maps. The sign detector has not resolved them.

| Chart | Largest / smallest stretch |
| --- | ---: |
| Spherical midpoint | 1.163282783–1.163282786 |
| Equal area | 1.138641315–1.138641318 |

If all directional lengths agree after rescaling to relative error ε, the larger stretch ratio divided by the smaller cannot exceed (1+ε)/(1−ε). This follows by applying the two length bounds to the extrema over unit directions. Therefore ε ≥ |s₁−s₂|/(s₁+s₂). The receipt rounds this lower bound down in parts per million.

| Reporters | Electric area in squared light ticks | Stretch ratio | Error required for midpoint | Error required for equal area |
| ---: | ---: | ---: | ---: | ---: |
| 18 | 1.454791 | 1.180228 | 0.7230% | 1.7933% |
| 256 | 1.626194 | 1.055975 | 4.8353% | 3.7667% |
| 412 | 1.632342 | 1.070097 | 4.1723% | 3.1033% |
| 3,269 | 1.527246 | 1.012170 | 6.9462% | 5.8801% |

All twelve windows give separated bounds. The [control](test_read.py) passes a synthetic matched metric with a sevenfold length rescaling and checks all six corner permutations. These bounds concern directional lengths of the inferred metrics. Instrument and modelling errors require separate propagation.

## What remains for the physical scale

An isotropic long-wave metric in the same undeformed equilateral reference would have s = 1. The [Collider's 1.633991](https://github.com/muellerberndt/large-defect-collider/blob/1a06d089ea593c5766fc8b0a6a825542faca4f7b/science/sphere_light/NOTES.md#L296-L309) is a spectral estimate that includes an icosahedral shape correction. Its area scalar cannot remove a mismatch of directional ratios. The test does not bound the true large-scale Level 202 limit. A varying metric, a different map, an anisotropic material response or a change in the relation between local and coarse directions requires another comparison.

Even where shapes agree, let T be the light length of one comparison and Z the common Maxwell coefficient in the [two-cost calculation](../../../../light_area/collective/AREA.md). Replacing T by λT, Z by Z/λ and every proper area by λ² times itself preserves TZ, the areas in T², all sign angles and the recorded responses here. The missing absolute ruler is an independently calibrated length or area on that same physical section. These test results supply no effective Λ or astronomical falsification.

Run from RER. Add `--mounted` and the release observations directory for the survey check.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.screen.ruler
python3 -B -m "$p.read"
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/screen/ruler
~~~
