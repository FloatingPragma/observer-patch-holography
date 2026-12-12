# Does a rotated probe keep the same modular time?

**The cap and its complement can sharply bound a response that the cap alone struggles to resolve.** At the first registered pole cap, turning the dipole by a right angle moves the proposed clock ratio from 0.8703–0.8719 to 0.8144–0.8159. Even allowing another 3% on each gives disjoint intervals. The same test on the fivefold symmetric control returns 0.8842 in all four directions. Symmetry explains a common response there, but leaves its value free.

[Design](DESIGN.md) · [Inference and bounds](BOUNDS.md) · [Local counters](counters.json.gz) · [Local results](result.json) · [Two-group measurements](complement.json) · [Tests](test_response.py)

## Which records decide the comparison?

On the complete Level 3 sphere, take the group centred on the native pentagon at the first landmark of base face 0. The observers on each side of its boundary measure differences of the electric potential and the centred magnetic flux on their faces. They condition on the total flux. On matched preparations they also compare products of potential differences across the boundary. This last comparison gives the tighter reading. The reference is the specified Gaussian ground of the face step. The resolution is one part in 10¹³ in absolute covariance units for the calculated means. There is no detector shot sample here.

Keep the [flat disk, total-flux constraint and angular ordering](../area_identity/README.md) fixed. On the plane tangent to the pole, take one axis toward the second landmark, the other perpendicular to it. Use the earlier tapered dipole in these two orientations and the two diagonals. For each, divide the inverse modular response by the corresponding constrained disk response. A geometric rate that multiplies the disk response on this probe family must give one Q for all four orientations. That test uses no predicted rate or adjusted gain. A cap where only one particular orientation works would require an independent reason for selecting it.

| Preparation | Counted share s | Earlier transverse dipole | Perpendicular | Sum | Difference | √(1−s) |
|---|---:|---:|---:|---:|---:|---:|
| Registered | 688/3840 | 0.870294–0.871891 | 0.814369–0.815861 | 0.817864–0.819113 | 0.868871–0.870748 | 0.905999 |
| Every offer enabled | 755/3840 | 0.884069–0.884376 | 0.884088–0.884356 | 0.884111–0.884334 | 0.884086–0.884358 | 0.896318 |

The [local calculation](certify.py) uses only the within-cap covariances. For the first registered pair it gives 0.652674–0.882991 and 0.660941–0.830451. These intervals overlap. The [joint calculation](complement.py) uses the small correlations with the outside faces directly. Local fluctuations near a pure mode respond to their **squares**, so that a small local uncertainty can conceal a much larger error in those correlations. We also computed each response by the original conditional principal-angle instrument, independently of the shared measurements. All eight central numerical values fall within the new intervals.

## What the exact symmetry forces

On the fully enrolled control a turn by one neighbour about the pole generates a fivefold symmetry. The [test](test_response.py) continues that permutation through every adjacent triangle, verifies the fifth power, the face weights and the membership of both pole caps, and checks the dipole and disk calibrations under the rotation. The conserved quadratic form and its Gaussian ground respect this permutation. For an exactly equivariant dipole plane, each symmetric two-dimensional response matrix therefore commutes with a rotation of nonzero sine. Comparing two entries forces both diagonal entries equal and the mixed term zero. This holds separately for the cap and disk, so the quotient is independent of orientation. [Lean proof of that implication and the registered interval split](Orientation.lean)

A common value would still need the physical clock comparison. The [Einstein paper](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2927-L2950) reports a close conformal clock profile on small spheres. Its [conditional normalization theorem](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3762-L3791) assumes a common limiting algebra, geometric support flow, cross-ratio rigidity and an independent normalization. The finite comparison here tests the stronger proposal of an exact scalar on this prepared dipole plane. It leaves open a selected clock, a controlled refinement limit and the relation to a stationary observer's proper time. It supplies no extrapolation of the discrepancy or of the full-enrollment control to Level 202.

## Replay

The release is `20261203-electric-seams-v1`, seed 2026120113. Acquisition verified the Level 3 manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135` and matched its archive to the repository copy. From RER with the research environment and sibling Collider checkout run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.cap_response
python3 -B -m "$p.measure"
python3 -B -m "$p.complement"
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_28/cap_response
(cd Lean && lake env lean -j 1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/cap_response/Orientation.lean)
~~~

Add `--archive` and the mounted Level 3 directory to the first command for a new archive comparison. Use `--receipt-only` on both readers for the interval calculations from the stored counters without rebuilding the experiments. Numerical calibration and trial selection can vary between linear algebra libraries.
