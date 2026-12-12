# Six stations can identify a horizon. A seventh tests their ruler

**Two groups of three suffice on the round vacuum branch.** Each station
marks a sphere about itself. Suppose each of the three stations in the
other group lies exactly on that sphere, in both directions. These nine
comparisons force every marked sphere to be an equator. An independent
area measurement of one such complete sphere would suffice for Λ.

At Level 202 we tested a way to make these marks. Treating the second
electric response time as a precise distance leads to contradictions in
**all 151,634** eligible partitions in this aperture. A station that
should answer on the second comparison answers on the first. Rounding
unequal distances to the same count can explain the example on a flat plane.

[Reader](read.py) · [Records](record.json) · [Lean proof of the eleven-tie case](Cut.lean)
· [Geometry tests](test_cut.py) · [Collider test](test_engine.py) · [Area implication](../static_cap/README.md)

## The geometric implication

Use a common comparison of six distinct marked events with the intrinsic
distances of a round three-sphere of radius R. For the physical result
require the time-symmetric section of the four-dimensional de Sitter
branch with Λ = 3/R² and the [same stress reference](../volume_readout/VACUUM.md).
Take the horizon of the freely falling observer normal to this section
at the centre of a marked sphere. Its section is the equator at distance
πR/2. In conformal coordinates the metric is R² sec²η times the unit
cylinder metric −dη² + dΩ₃². The light ray ending at the observer's future
tip η = π/2 spans angle π/2 from η = 0. A different slice, a mere Einstein
vacuum or an observer moving relative to the section need their own relation.

Call the triples (A,B,X) and (C,D,Y). Each centre may choose a different
radius. Symmetry of distance and connectedness of the nine cross pairs
force a common cross distance d. In the unit-vector representation in
four real dimensions every cross dot product is q = cos(d/R).

1. A−B and A−X span a plane U. A line meets the unit sphere at most
   twice. The other triple gives a plane V.
2. On subtracting two equal dot products, every vector in the first
   triple is perpendicular to V. Similarly the second triple is
   perpendicular to U. Thus U and V are perpendicular and together
   exhaust four dimensions.
3. Each triple lies in its own difference plane, and **q = 0**.
   The area S of any one complete cut is 4πR² sin²(d/R) = 4πR².
   This proves ΛS = 12π. None of the comparisons fixes a length
   unit, measures the area or counts the cells on that cut.

In flat three-space each triple would also be noncollinear because
it lies on a sphere around an opposite point. Subtracting squared
distances would require two orthogonal planes in three dimensions.
With just two stations versus three, even on the round branch there
is a free parameter. In an orthonormal basis take
c e₀ ± √(1−c²)e₁ against three distinct points c e₀ + √(1−c²)v
with v on the unit circle of the other two axes. Every cross dot is
c² for any 0 ≤ c < 1. This explains the size of the test among
complete two-group comparisons.

The construction concerns distances inferred by observers. A finite
symmetric light echo with relay at η = 0 would have angle equal to
the reception time η < π/2 and positive q. Such an echo cannot
directly measure the horizon. Nor are the six stations themselves
one round two-sphere of cells. Their differences span four dimensions.

## A falsification using only first contacts

Suppose every second contact is exactly on its station's cut and every
first contact lies strictly inside. Use this rule throughout the named
aperture. Require the three internal pairs of each triple to be classified.
Once q = 0 all within-triple products are nonnegative. No two distinct
members are antipodal. Any two therefore span their plane.

* Two ties in a triple are impossible. The other two vectors would be
  parallel or antiparallel on the line perpendicular to the common vector
  in that plane.
* A seventh station tied to two in a triple is perpendicular to the
  entire plane. It cannot answer the third on comparison one.
* If A and B tie while X answers both on one, X is a strictly positive
  combination of A and B. Any station answering both on one or two,
  at least one on one, must answer X on one. The same test applies
  in the other triple.

For the special pattern with A,B and C,D tied internally and the four
other internal distances shorter, [Lean](Cut.lean) derives q = 0 by
expanding X and Y on the four base stations for 0 ≤ q < 1. It checks
the seventh-station implication with this basis. The difference-plane
argument also covers negative q and groups without an internal tie.

A compatible control uses the four unit axes for A,B,C,D, the normalized
sums A+B and C+D for X,Y and the normalized vector −2C−D for Z. Only
the X,Z classification differs from the example below when negative
dot products are left unclassified.

## What the stations record

These are commissioned comparisons on the [two Level 202 surveys](../light_area/collective/README.md)
of release `20261203-electric-seams-v1`. The [receipt](record.json) gives
both SHA-256 manifest digests and the port digest. Observer 0 is
1597151118. The 369 enrolled stations have three peers and three
distinct incident faces through face depth six in the 1,059-face
aperture. This selects the apparatus. No graph distance is used as a
signal reading.

On separate matched copies launch one balanced booked transfer along
each of 738 distinct links and compare with its parked copy. Divide by
the signed unit change, orient the currents outwards and let each
receiver report the three changes after each of two free field steps.
The [exact recurrence and preparation](../light_area/collective/pilot.py)
use the incident faces with no missing column needed through step two.
A report number orders these comparisons. It carries no assumed proper
duration. Each non-neighbour pair gives a three by three block. The
reader checks transposed reciprocity and vanishing row and column sums.
Hence any two channels at each end suffice for the exact zero test.
The full blocks give the resolution stated below.

Of 67,896 pairs, 369 share a link and are set aside. There are 2,035
first contacts at one and 4,865 at two. The other 60,627 are
unclassified. The smallest maximum absolute entry at first contact
is 1/72 at one and 1/2592 at two. With absolute error ≤ 0.0001 in
each full-block entry, threshold 0.0002 separates these from zero.
The independent Collider step checks the example in both orientations,
including a restored control, to absolute error 10⁻¹². The simulated
launches are distinct from archived spontaneous events.

| Station | Owner | A | B | C | D | X | Y | Z |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A | 1597150793 | · | 2 | 2 | 2 | 1 | 2 | 2 |
| B | 1597172484 | 2 | · | 2 | 2 | 1 | 2 | 2 |
| C | 1597172106 | 2 | 2 | · | 2 | 2 | 1 | – |
| D | 1597172144 | 2 | 2 | 2 | · | 2 | 1 | – |
| X | 1597172097 | 1 | 1 | 2 | 2 | · | 2 | **1** |
| Y | 1597172146 | 2 | 2 | 1 | 1 | 2 | · | – |
| Z | 1597150784 | 2 | 2 | – | – | **1** | – | · |

At Z, the A and B blocks start at two with respective peak magnitudes
1/162 and 1/648. The predicted X tie fails with a first reading of
1/18. Dashes play no part in the exclusion. All 21 patterns with one
internal tie per triple admit a contrary seventh station even when
choosing two port peers per station with all 21 endpoints distinct.
This is a retrospective consistency check.

The broader search orders each triple by owner and orders the two
triples by their smallest owners. It allows any mixture of internal
ones and twos. Counts assign the first applicable reason. The groups
overlap and are not independent trials.

| Check | Partitions excluded |
|---|---:|
| At least two internal ties in a triple | 68,638 |
| An outside station tied to two and inside the third | 82,956 |
| Another triple tied across to one group, with two internal ties and one short pair | 40 |
| Unresolved in this search | 0 |

## How a count can mimic the geometry

In the order A,B,C,D,X,Y,Z use the planar points
(−67,0), (67,0), (−67,120), (67,120), (0,0), (0,120), (0,−90)
divided by 100. Round distances up and leave counts above two blank.
This reproduces the whole table. Lift the points by adding the
coordinate √(R²−x²−y²) for any R ≥ 10. Spherical distance is at
least the planar distance and at most the lifted segment length.
The squared stretch of the line is bounded by 100/(100−1.8889)
because the largest squared radius is 1.8889. The [rational check](test_cut.py)
finds the same bins throughout. This alternative accounts for the
classification alone. It makes no claim about the amplitudes.

## Resolution required of an independent ruler

For the eleven ties of the special pattern, let the eleven long
distances be within a fraction δ of d, with d ≤ πR/2 and all four
short distances at most d/2. On this branch **δ = 0.001 would imply
ΛS/(12π) > 0.99256** for the sphere of nominal radius d. This
tolerance concerns distances. The precision of an electric reading
alone does not establish it.

Divide the unit Gram matrix by 1−q, with q = cos(d/R). Replace
long distances by d to form the ideal matrix. Its A,B,C,D block
is B = I + t 11ᵀ, t = q/(1−q), with 1 the column of four ones.
For a short distance h put u = (cos(h/R)−q)/(1−q). Then
1/√2 ≤ u ≤ 1 by the half-angle formula. Each error in a long entry
is at most ε = 2δ + δ² by monotonicity of sin(x)/x on these angles.
Diagonals are unchanged.

Write the ideal X column above its last two entries as x = t 1 + v
with v supported on A,B and entries their two values of u. Let s_X
be their sum. Define y and s_Y similarly on C,D. Put c = q/(1+3q).
Then B⁻¹x = v + c(1−s_X)1. The ideal mixed Schur entry is
c(1−s_X)(1−s_Y). The column z_X = (−B⁻¹x,1,0) has 1-norm at
most 1+s_X since the two positive entries stay positive and the two
zero entries shift by the same amount. Likewise for z_Y.

For perturbation E, the actual base block has smallest eigenvalue
at least 1−3ε > 0. The full Gram matrix has rank at most four,
so the actual Schur entry is zero. Eliminating the base coordinates
after the ideal elimination gives the exact change

    z_Xᵀ E z_Y − (Ez_X)_baseᵀ (B+E_base)⁻¹ (Ez_Y)_base.

Its magnitude is at most a(1+s_X)(1+s_Y) with
a = ε + 4ε²/(1−3ε). Both sums are at least √2. Thus
c ≤ b = a((√2+1)/(√2−1))². At the stated tolerance b < 1/4 and
q ≤ b/(1−3b) < 0.08626. The [numerical check](test_cut.py) uses
the unrounded bound for 1−q².

## What would settle the area comparison

A qualified survey with the nine exact equalities and the independent
area of one whole cut would establish a horizon strength on this
branch. For the [Level 202 number](../static_cap/README.md) that same
area must be 20 × 4²⁰² P★ ℓP². The [local action](../grain/README.md)
leaves a normalization freedom. The failed contact test excludes
only this interpretation on this aperture. It gives no value of Λ
and no discrepancy with ΛCDM.

From the repository root, with the Collider checkout alongside for
the independent engine test, run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/common_cut
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.common_cut.read | diff - "$d/record.json"
python3 -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Cut.lean")
~~~

Add `--mounted` and the [observations path](../../../RUNS.md#local-data-and-collider)
to the reader to check the original surveys.
