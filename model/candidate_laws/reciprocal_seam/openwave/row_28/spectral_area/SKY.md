# Do the three lowest electric modes cover the sky?

**Yes, with absolute winding number one on all four charts.** The registered Level 4 sky also has five small triangles facing backwards, and about a third of the native owner triangles collapse to zero solid angle. A single winding establishes coverage. It leaves the local distortion visible.

[Measured construction](read.py) · [Sky calculation](sky.py) · [Receipt and archive digests](sky.json) · [Independent checks](test_sky.py)

## From the first two readings to a direction

Use the same complete [c2 charts](../../../SPEC.md#declared-construction) as the [short-record experiment](DESIGN.md). On fresh copies the rim observers launch a unit electric circulation at each face with zero magnetic difference. They sum its signed return there at launch and one field comparison later. Observer 0 receives the pooled comparisons. The native port order and signed incidence C are supplied. These are simulated follow-ups on release `20261203-electric-seams-v1`. Full enrolment is a control on the same wiring.

Write G = CᵀC. The two readings at face i satisfy

    yᵢ(0) = Gᵢᵢ,       [yᵢ(0)−yᵢ(1)]/2 = Σⱼ Gᵢⱼ² dⱼ.

The [diagonal calibration](read.py) solves for d without using face weights as input. The replay separately checks 1/dᵢ against three times the native corner count. Put D = diag(d), Z = √D G √D and W = Σᵢ 1/dᵢ. A field phase φ has Z eigenvalue 1−cos φ. Use the three lowest nonconstant orthonormal eigenvectors u. The fourth lies above this group on every chart.

For face i form the vector Fᵢ with components √(Wdᵢ/3) uᵢₖ. With weights pᵢ = 1/(Wdᵢ), its weighted mean vanishes and its weighted second moment is I/3 by orthogonality to the constant mode and within the triplet. Thus mean squared length one is automatic. A round dipole would have **unit length at every face**. Check lengths before assigning directions nᵢ = Fᵢ/|Fᵢ|. All comparisons of dot products survive a common orthogonal change of basis. The direction between two faces therefore follows from their calibrated records and the chart. A physical bearing measurement would require a separate comparison.

| Chart | RMS length error | Largest error | Active triangles | Repeated corner | Opposite orientation |
| --- | ---: | ---: | ---: | ---: | ---: |
| Level 3 registered | 6.407% | 14.353% | 786 | 494 | 0 |
| Level 3 full | 0.767% | 2.155% | 1,280 | 0 | 0 |
| Level 4 registered | 2.863% | 7.967% | 3,352 | 1,768 | 5 |
| Level 4 full | 0.768% | 2.167% | 5,120 | 0 | 0 |

The root-mean-square error uses p. The owner counts include all native corners, including those assigned to merged faces outside the enrolled component. No distinct-label triangle is degenerate on these four maps.

## Counting the winding

At each native owner recover the three face labels in cyclic slot order. Continue each oriented slot at the next slot after its reciprocal. Join both sides of a missing seam. The replay checks that every directed side cancels against its reverse over the complete list. Fill each triangle by radial projection of its flat chords. Every edge has positive endpoint dot product. For directions a, b, c the signed solid angle is

    Ω = 2 atan2(det(a,b,c), 1 + a·b + b·c + c·a).

The absolute value of ΣΩ/(4π) is one. On registered Level 4, Σ|Ω|/(4π) is **1.000002251**. Owners 162, 194, 1617, 2347 and 3576 have the minority sign. A second dense eigensolve using the corner census recovers the same five. The smallest noncollapsed absolute determinant across all charts exceeds 1.28 × 10⁻⁶.

An integer check rounds each direction times 10⁸ and counts signed intersections with the ray (1,2,3). The ray belongs to a triangle interior precisely when all three determinants replacing one column by the ray have the original determinant’s sign. The check rejects edge hits. This gives the exact winding of the rounded map. Moving each unit vector by at most 10⁻⁸ keeps every noncollapsed determinant sign since the change is bounded by (1+10⁻⁸)³−1. The positive edge dot products persist, so this motion is a continuous deformation of the computed map. The eigenvectors themselves are numerical, with residual norm below 10⁻¹⁰.

Reflect all directions on the far side of face 0’s equator into its hemisphere. This control preserves each vector length and gives winding zero on every chart. A common change of field step also cancels from Wd and leaves the directions unchanged. The winding tests angular coverage of the reconstructed modes. It gives no absolute length, proper curvature or horizon identification.

From RER run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.spectral_area.sky
python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_28/spectral_area/test_sky.py
~~~
