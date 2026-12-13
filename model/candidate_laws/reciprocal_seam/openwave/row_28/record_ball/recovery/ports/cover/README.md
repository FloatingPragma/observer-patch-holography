# One angular cover directly from archived counts

**The corrected colour differences give one cover with no ideal angles
supplied.** Both panels have the same orientation on all twenty
labelled triangles. The pooled certificate uses 300,795 archived
trials. It tolerates an arbitrary common invertible linear change of
detector coordinates. The raw differences fold along fifteen edges.

[Design](DESIGN.md) · [Counts analysis](read.py) ·
[Face checks](record.json) · [Independent tests](test_cover.py)

## Three numbers per port

Use the [held counts](../../../../../../runs/level202-r7904/signed-detector-summary.json)
on charts 30 and 31 in the reporting core of release
`20261203-electric-seams-v1`. The receipt checks the radius-7904 run
manifest (SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac),
the count file and its association to the recorded rows. Take the
corrected arm of the [signed comparison](../../../../normal_transport/README.md).
For each blade subtract the fraction reporting plus after the inverse
pulse from that fraction after the forward pulse. Take blades 13, 7 and
5, negating the second difference. Retain all three numbers per port.
No predicted angle or tabulated response enters the calculation.

These are comparisons across reporting owners, pooled by setting.
Observer 0 cannot be presumed to have collected the pool. The declared
pulse, correction, common port names and face list are inputs. The
two panels have the same predicted corrected contrasts under the
registered calibration. We also check each panel separately.

## Count the covers

Take each triple with all three sides in the declared edge list. Use
the directions of the nonnegative linear combinations of its three
vectors. This chooses the shorter arcs. The checks use rational numbers.

1. Compute the determinant of each ordered triple. It must be nonzero.
   Orient each triangle by its sign. For a common edge the induced
   directions from the two triangles must oppose one another. A pair
   which agrees folds the surface back along that edge.
2. Express (1,1,1) in every triple. No coefficient is zero. Count
   the triples with three positive coefficients. Just ports 2, 3
   and 4 contain this direction in both panels.
3. Join any two generic directions by a path avoiding all vertices
   and crossing triangle edges transversely. At an opposed edge one
   sheet leaves and another enters. Even if several edges coincide
   the changes add to zero. Every generic direction is counted once.
   The boundaries have zero area. The total is exactly 4π.

The linear functional taking value one on each of three independent
vectors puts all three in an open hemisphere. Positive combinations
up to a common factor cover the interior of their face one-to-one.
The [tests](test_cover.py) also add the spherical areas directly.
The [weak comparison](../README.md) has no fold by the first test
and **seven** sheets by the second. Orientation alone misses that.

| Comparison | Trials | Folds | Faces containing test ray | Lower integer bound on nσ² |
|---|---:|---:|---:|---:|
| Corrected 30 | 229,126 | 0 | 1 | 69 |
| Corrected 31 | 71,669 | 0 | 1 | 18 |
| Corrected together | 300,795 | 0 | 1 | 108 |
| Raw together | 300,795 | 15 | 1 | 0 |
| Corrected with blades 22, 23 and 10 | 301,178 | 16 | 0 | 0 |

Blades 22 and 23 lose their signal when the electric record is
traced. The last two empirical drawings fail the checks. Their small
margins prevent inferring the topology of their means.

## How much error can change the result?

Write M for a measured triple of rows. Let σ be its least singular
value and n the least floor of 4ab/(a+b) over the forward and inverse
shot counts a,b in all 36 contrasts. Positive leading minors of
n MᵀM − kI prove nσ² > k. On the pool n = 8198. For every face
an error smaller than its σ in Frobenius norm keeps the determinant
nonzero throughout straight interpolation. The covering count is
then constant. Locally one can choose a generic ray away from all
edges. Its coefficients retain their signs in a neighbourhood, and
at each drawing the crossing argument makes the count independent
of the chosen ray.

Under the [conditional shot model](../../../../normal_transport/README.md),
draws are independent once settings and charts are fixed. For a face
let X be the nine contrast errors multiplied by √n. Hoeffding gives
E exp(v·X) ≤ exp(‖v‖²/2) for any v, since entries use disjoint draws.
Integrate over v = √(2t) Z for an independent standard normal
nine-vector Z. For 0 < t < 1/2,

    E exp(t ‖X‖²) ≤ (1−2t)^(−9/2).

Take t = (1−9/105)/2. The probability any of the twenty errors has
squared norm at least 105 after rescaling is at most

    20 (105/9)^(9/2) exp(−48) < 1.81 × 10⁻¹⁵.

This gives a simultaneous confidence set for the fixed pool and reader.
It excludes a different covering count at the stated threshold.
It covers neither exploratory reader selection nor physical calibration
errors. The archive holds a single seeded run. The two separate panels
report empirical counts only.

## What is the area of a patch?

Any common nonsingular linear change of coordinates induces a bijection
of the unit sphere after normalization. Positive gains per port also
leave all the cones unchanged. Yet a chosen triple can be mapped to
three equally spaced azimuths at any one colatitude strictly between
zero and a right angle. The spherical triangle ranges continuously
from almost zero to almost a hemisphere. The test fixes total solid
angle and permits very different shares per patch. To apply the
[static argument](../../../../static_cap/README.md) we need the physical
section, its angular correspondence and an absolute area or length.
The calibration of twelve local settings as the twenty root faces
of the whole screen is open.

Run at the research repository root.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.ports.cover
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/ports/cover
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
~~~
