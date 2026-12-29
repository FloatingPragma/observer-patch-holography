# Can four stations tell whether an incoming angle is acute?

B receives the job from 30 on its third local receipt. Its pilot from station 2 identifies a second incoming direction. B, C, 30 and 2 have six independently priced pairwise work ranges. Even if **all six** are intrinsic shortest-path distances in a round three-dimensional geometry, they allow the angle at B to be acute or obtuse. This also holds if the incoming leg from 30 and the reference leg from 2 follow those shortest paths. Reversing both directions leaves their angle unchanged. [Signed paid surveys and detector arrivals](../README.md)

| Ordinary B3, 96 grants | Angle between the two incoming directions at B |
|---|---:|
| Inverse radius 1 per work-length unit | 81.57717° |
| Inverse radius 2 per work-length unit | 113.90933° |
| Inverse radius 2.02 per work-length unit | 115.25329° |

The same two inverse radii 1 and 2 give opposite signs of the tangent dot product on both dose settings (24 and 96), for the ordinary, 115-guide and 23-guide releases. The parent acquisition repeats on both mounted collars. The source-reversed and blank flights miss the detectors. The supplied screen-chart reading of 114.64537° can also be matched at B on the ordinary 96-grant survey by choosing an intermediate inverse radius between 2 and 2.02. This agreement uses B's reading to select the radius.

**How the range check works.** Write \(s\) for inverse radius and \(d_{ij}\) for a measured range. The four-by-four matrix \(G_{ij}=\cos(s d_{ij})\) has strictly positive leading principal minors for \(s=1\) and throughout \([2,2.02]\). It is therefore the Gram matrix of four independent unit vectors \(u_i\) in four dimensions. The vector solving \(v\cdot u_i=1\) puts all four points in one open hemisphere. Each \(s d_{ij}<\pi\), so on the three-sphere of radius \(1/s\) all six shortest arc lengths equal their measured values. The tangent cosine at B has the sign of \(G_{30,2}-G_{B,30}G_{B,2}\). The [reader](read.py) certifies the minors and signs by outward-rounded interval arithmetic. On the ordinary 96-grant survey the endpoint cosines bracket the entire rounding interval of the quoted screen angle by continuity.

This comparison uses the four stations with measured ranges to station 2. A common reconstruction of other funded stations, or of the entire multihop path as a single free ray, imposes additional conditions. The range ambiguity identifies what an independent angular reading at B could decide. The [post-B radial test](../RADIAL.md) gives a separate exclusion for the later part of the path.

Run `python3 -ISB read.py` here to replay the six surveys.
