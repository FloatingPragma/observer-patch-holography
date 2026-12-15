# Recovering the surface and bounding its volume

[Observer experiment](README.md) · [Signed inverse](survey.py) ·
[Integer checks](solid.py) · [Independent tests](test_survey.py)

## What information is supplied?

The reader receives a matrix G of signed first drops and
the groups of ports belonging to each home. The columns
correspond to separate interventions. Assume a connected
difference graph. Each active row measures a difference
between two nodes. Silent rows are allowed. Each node has
at least two distinct neighbours. For an oriented incidence
C with rows on the reported links and a diagonal weight
matrix A, the model class is

    G = C A⁻¹ Cᵀ / 9,     Aᵢ = kᵢ/6,     1 ≤ kᵢ ≤ 1024 integer.

This follows from the [two shears](../depth/README.md)
with step 1/3. It is an assumption when inferring the
operator from the reports. The registered fixture
independently supplies such a graph to the test harness.
Require absolute error at most 10⁻⁸ per matrix entry.

## How to name the nodes from signed reports

* Drop silent rows. Two active reports are parallel up
  to reversal precisely when their absolute cross reading
  equals both diagonal readings. Missing one end costs
  at least 2/(3 × 1024). Keep a representative temporarily.
* Two distinct remaining reports have a common node
  precisely when their product reading is nonzero.
  For three pairwise intersecting differences, the
  product of the three pair readings is positive at a
  common node. If the three form a triangle, each end
  occurs with opposite signs and the product is negative.
  See the [scalar identity](Bearings.lean). Thus a pair
  and all positive completions name the entire set of
  reports at that node. A pair alone can name a node.
* The absolute reading of such a pair is 2/(3k).
  Adjacent possible values differ by over 6 × 10⁻⁷.
  Round the inverse and verify the whole matrix. The
  nonzero and parallel decisions allow the entry errors
  on either side. Orient one difference and propagate
  the signs at shared ends. Connectedness leaves only a
  simultaneous reversal and node renaming.

Restore all parallel reports. On this registration 6526 of
6789 rows are active. The [test](test_survey.py) shuffles
addresses, reverses signs and perturbs readings before
matching every recovered column and weight against the
withheld fixture. For any group of links, the rank of
its square is the rank of the incidence on those rows.
Each connected component contributes its vertex count
less one by the constant kernel. This gives ranks 2, 3,
4 on the two paths. The least positive eigenvalue across
those six squares exceeds .049.

## Which frequencies?

Set L = CᵀC. For Lx = μAx the matched clock has
θ = 2 asin(√μ/6). The constant mode gives zero. At each
integer cut k use outward-rounded [symmetric elimination](../pair_source/pulse.py)
on 6000L − k diag(6A). The number of negative pivots
less one counts positive μ below k/1000.

| k | 25 | 29 | 74 | 140 |
| --- | ---: | ---: | ---: | ---: |
| Count | 0 | 3 | 3 | 9 |

Thus the gap between the third and fourth frequencies
has ratio at least √(74/29). Within either cluster the
ratio is at most 1.01 √(140/74) or 1.01 √(29/25).
On this range the derivative of asin lies between
1 and 1.01. No three-dimensional coordinates enter
the choice.

Take the first three columns X orthonormal in A with
weighted mean zero. The low part of G is the Gram
of CX/3. Integrating these differences and centring
therefore fixes the node coordinates X up to a common
orthogonal map. Conversely the recovered graph gives X
directly. The RMS radius is √(3/ΣA) = √(3/2560).
It uses all 1678 nodes. The measured rank fixes the
number of linear components of this response. The
choice of a Euclidean interior is an extra convention.

## Which triangles count?

For each home with three distinct incident nodes take
the unordered triple. In the 3352 triples, five pairs
repeat. Each encloses a node with just two neighbours
in the recovered graph. Keeping both copies gives a
fold. In the reduced survey skip triples through any
of those five nodes. Preserve all their contributions
in L and A. This is a separate choice after inspecting
the failed mesh.

Orient each remaining triangle (a,b,c) to positive
determinant about zero. The code counts each directed
edge exactly once and checks its reverse. The ordered
neighbours at each vertex form a single cycle. The
Euler characteristic is two. Positive determinants
project the triangles to oriented spherical triangles.
Across a shared edge they lie on opposite sides.
Around each vertex the incident sectors make a positive
integer number of turns. Thus the number of coverings
of any direction away from projected edges is constant,
since edge crossings add one and remove one. Choose
the ray (1,2,3). It lies on no edge plane. Exactly one
triangle has all three edge determinants positive with
that ray. The covering number is one. Consequently
each vertex has one turn, each direction has a unique
surface point, and the tetrahedra from the origin fill
the interior without positive-volume overlaps.

## Error on the ideal surface

The eigensolver supplies a proposal. Round X and μ to
multiples of 2⁻⁴⁸, writing the results as U and r. The
[integer audit](solid.py) checks, in Frobenius norm,

    ‖UᵀAU−I‖ ≤ 10⁻¹⁰,
    ‖A⁻¹ᐟ²(LU−AU diag r)‖ ≤ 10⁻¹¹.

For the second test, the scaled integer residual is
6s LQ − diag(6A)Q diag(sr), where s = 2⁴⁸ and Q = sU.
Divide its squared norm by 6s⁴ for an upper bound since
each entry of 6A is at least one. The proposed r values
lie strictly between .025 and .029. All omitted modes
are separated by more than .02, including the constant.
In weighted coordinates the component outside the exact
three-dimensional space therefore has Frobenius norm
at most 5 × 10⁻¹⁰. Projecting changes the Gram matrix
by at most its square. Orthonormalizing the projection
by its polar factor costs less than 1.1 × 10⁻¹⁰, since
each singular value differs from one by at most the
error of its square. Returning from weighted coordinates
costs a factor at most √6. After one common choice of
axes, every point differs by less than 2 × 10⁻⁹.

The integer points in units of s have norms below .039.
Changing one row of a determinant at a time bounds its
error by 3 × .04² × 2 × 10⁻⁹ < 10⁻¹¹. The smallest checked
absolute determinant exceeds 4 × 10⁻⁹. The entire linear
deformation to the ideal surface preserves orientation.
The covering count stays fixed since the radial projection
varies continuously and never passes through zero.
Equivalently, at each intermediate mesh a ray off all
edge planes keeps its count on a neighbourhood.

Sum the positive determinants and divide by six.
Dividing again by the cube of the RMS radius gives
4.12921596 with error at most .00013885 including
rounding at eight decimals. The bound assumes the stated incidence family
and sufficient resolution for its discrete recovery.
It covers neither other mesh choices nor conversion to
physical volume.
