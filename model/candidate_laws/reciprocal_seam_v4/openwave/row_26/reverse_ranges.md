# Would reversing the ruler fix the six ranges?

**No decreasing conversion of one pair rate at a time fits the exact six-holder records in three flat dimensions.** This conclusion requires no choice of which pairs should be opposite. It also covers shortest distances in a single constant-curvature space form. A comparison formed jointly from several records is a different proposal.

[All assignments](reverse_ranges.json) · [Calculation](reverse_ranges.py) · [Independent rank checks](test_reverse_ranges.py) · [Dual comparison](dual_face.md)

## 2a · Same observations, reversed conversion

Use the [fifteen terminal comparisons](mirror_ranges.md) of 288, 291, 290, 481, 483 and 480 at the same continuing count on the Level 4 guide. These are the same simulated follow-ups on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Let q = 1−2 Pr(equal). On each preparation the three pairs 05, 14 and 23 have higher q than the other twelve. A reversed ruler assigns these three a common shorter distance D and all others a common d>D.

## 2b · A rank test before choosing axes

The [centred Gram matrix](mirror_ranges.md#a-finite-error-allowance-for-the-flat-affine-test) has eigenvalues D²/2 three times, d²−D²/2 twice and zero once. For 0<D<d this gives rank **five**. Relabelling preserves the spectrum. On a sphere or hyperboloid the ambient rank bound instead requires C(D)=2C(d)−1, with C the curvature-scaled cosine or hyperbolic cosine. On shortest geodesics this forces D>d. This restriction uses one common lift of the distances. It does not cover arbitrary spatially varying curvature.

The numerical controls below allow each equality frequency an independent error ε. For a conversion f let Δ be the largest change of f(q)² over q±2ε. Double centring and halving the squared-distance matrix costs at most 5Δ/2 in operator norm, using the row sums. The [receipt](reverse_ranges.json) verifies this is below D²/2 in each tested case. The flat rank exclusion thus survives these errors even if the fifteen corrected distances are all different.

## Could other pairs be diameters?

Try all fifteen partitions into three disjoint diameters, equivalent to all 720 labellings up to axis order and orientation. Fit one radius R per assignment. The table gives the smallest possible worst fractional discrepancy relative to 2R on diameters and √2 R on cross ranges. The percentages use ideal readings. The ε column applies to the separate flat rank test above.

| Length from q | Balanced | Nearby | ε |
|---|---:|---:|---:|
| 1/q | 25% | 17.16% | .005 |
| 1/√q | 17.16% | 17.16% | .005 |
| 1−q | 60% | 33.33% | .001 |

Divide the distances by the assigned factors 2 or √2. If the extremes are a and b, the best R is (a+b)/2 with error (b−a)/(b+a). At least one ordinary cross range of length d remains. Choosing only ordinary pairs as diameters minimizes b/a at max(√2,d/D). Thus even small deviations below **3−2√2** from the flat orthogonal pattern cannot suffice on exact inverted readings. The increasing [single-preparation control](mirror_ranges.md) fits exactly on one assignment per preparation.

For the wider class of squared ranges b−q with a **common unknown** b, nonnegativity on the balanced arm gives b≥15/17−2ε. The nearby arm then has nominal D²/2≥8/153−ε, exceeding the Gram error 5ε for ε<4/459. No uniform finite error claim is made for arbitrary decreasing functions.

The signed centre differences zᵢ=(xᵢ−x₅₋ᵢ)/2 use pairs of letter indicators. Their [dual vectors](dual_face.md) require the full three-axis Gram matrix. Neither operation is an inversion of each individual distance. That candidate needs a separate physical calibration.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.reverse_ranges"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_reverse_ranges"
~~~
