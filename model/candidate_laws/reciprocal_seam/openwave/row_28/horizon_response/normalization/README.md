# One class of equal readings can locate the outer sphere

[Five turns](pulse/turn/README.md) fix the interior radii in horizon units under the optical transport hypothesis. [Two successive turns](pulse/turn/TWICE.md) suffice with the common order hypothesis.

[Two return comparisons](pulse/README.md) suffice without a hand ratio if the same physical stations, prompt tracks and central event order are established. Either measured pulse sets a nonzero interior mark.

[Eight straight tracks and one interior mark](INCIDENCE.md) give a second test. It requires no distance ties.

**The five-ray test needs no angular or length calibration.** Observer 0
gets the same squared overlap, 1/2, in thirteen pair comparisons. If those
ties represent equal nonzero geodesic distances on a three-dimensional
static vacuum slice, the five marked positions lie on its horizon. The
centre bearings are then fixed up to a common rotation or reflection.
An alternative uses the twelve existing port readings and one extra sign.

This proves a finite implication and establishes its sign readings on
the named instrument. **Whether the ties are physical distance ties
remains open.** A second reconstruction below reproduces all sign
frequencies and puts the shell inside a larger static region. One
independent proper area is still needed for an absolute Λ. There is
no assumption about how much a late observer remembers.

[Design](DESIGN.md) · [Replay](read.py) · [Predictions](record.json) ·
[Independent checks](test_normalization.py) · [Scalar proofs](Normalization.lean)

## What is compared

Use the [existing probe](../../record_ball/recovery/screen/README.md)
on a–b–j at 1597151118 (observer 0), 1597151106 and 1597150785.
Compare the balanced home O with the two reports obtained on disclosing
each of three sharp probe readings. Record plus and minus at home
in each of the three sign bases X, Y and Z on matched copies. For
example on the X trial the first probe outcome occurs on half the
copies. On that half the joint X weights per original attempt are
(1/2, 0) and the joint Y and Z weights are (1/4, 1/4). The other half
reverses X. Their sum is the balanced reading in every basis. The
[full exchange](../../record_ball/recovery/read.py) leaves the electric
flux fixed on the two colours of equal charge.

Use only the home colour for the test after grouping trials. The group
name, partner, probe and disclosure history are unavailable to the
detector. For each pair of preparations with outcome distributions p
and q, minimize the squared overlap (∑ √(pᵢqᵢ))² over single-colour
measurements. At least one member of every tested pair is a pure ray v.
Writing ρ for the other sign table, the minimum is v†ρv. Indeed for any
positive measurement effects Eᵢ summing to the identity,

    ‖√ρ v‖ ≤ ∑ ‖√ρ Eᵢ v‖ ≤ ∑ √(tr(ρ Eᵢ) v† Eᵢ v).

The second inequality bounds the operator norm of √ρ √Eᵢ by its
Hilbert–Schmidt norm. The sign along v attains equality. Thus the three
existing sign settings suffice on this panel. On two pure signs n,m
the minimum is (1+n·m)/2. Against O it is 1/2.

| Compared preparations | Pairs | Squared minimum |
|---|---:|---:|
| O and any of +X, −X, +Y, −Y, +Z | 5 | 1/2 |
| Two of those five on different axes | 8 | 1/2 |
| The two opposite pairs | 2 | 0 |

The [receipt](record.json) pins both Level 202 manifests in release
`20261203-electric-seams-v1`, including radius 7904 SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The release gives the contacts. These are calculated follow-ups with
pure preparations, calibrated frames, booked controls, parking, sign
measurements and disclosure supplied. The same stations are used
throughout. The labels name reports on that path.

## Which implication forces the horizon?

Take the spatial geometry of a regular centred static vacuum on the
constant-curvature branch, with the [same stress reference](../../volume_readout/VACUUM.md).
Use shortest spatial geodesics in a simply connected three-dimensional
space form. In the positive case restrict to the closed hemisphere
centred on O. This is the [static spatial construction](../../normal_transport/README.md).
Optical lengths in the static frame obey different equations.

Require distinct spatial positions for the five rays, and just **one
class of distance ties**. All thirteen comparisons returning 1/2
must have one common nonzero proper distance D. No distance value is
assigned to 0. In particular, no opposite signs need be assumed
antipodal and no axes need be assumed orthogonal.

All five positions are at radial distance D from O. Write u for their
unknown unit bearings there. Each cross pair on different named axes
has the same bearing dot product d. In positive curvature 1/R² let
q = cos(D/R). The embedded points are (√(1−q²) u, q) on the unit
three-sphere, so equality of radial and cross distances gives

    q = q² + (1−q²)d,       d = q/(1+q).

The same equation holds in negative curvature −1/R² with q = cosh(D/R)
by taking the Minkowski product of (sinh(D/R) u, cosh(D/R)). In flat
space the ordinary cosine rule gives d = 1/2. All cases have d < 1.

Form the half-sum e and half-difference v of the two X bearings, and
f,w for the two Y bearings. Let n be the +Z bearing. Since the four
dot products between X and Y bearings are d, the nonzero vectors
v,w are orthogonal to one another and to both e and f. They are also
orthogonal to n. Thus e and f must be multiples of n in three dimensions.
Their dot products with n are both d. Consequently

    d = e·f = d²,       hence d = 0.

Equivalently the two Gram determinants of v,w,n,e±f vanish. For
x = ‖v‖², y = ‖w‖² and s = ‖e‖² + ‖f‖² they are
xy(s+2d−4d²) and xy(s−2d). The [symbolic check](test_normalization.py)
derives those expressions with both within-pair angles free.
[Lean](Normalization.lean) proves the scalar implications.

Only the positive case is possible, with q = 0. Thus D = πR/2 and
the marked directions lie on the equator. On the regular static
de Sitter branch this is the horizon section. No stationary clock
on that null surface is required. The directions v,w,n are now
orthonormal and e = f = 0. A distinct sixth marker matching the five
comparisons from −Z to O and ±X, ±Y must be opposite n. The reserved
sign readings give those five ties and zero overlap with +Z. This is
a consistency check within the calculation.

**Why keep the fifth marker?** Deleting +Z allows an interior solution.
Take q = 1/2 and d = 1/3. Use the four bearings (±√(1−d),0,√d) and
(0,±√(1−d),√d). All remaining ties hold and the opposite pairs are
farther apart. This proves the need for +Z on that reduced panel.

## The registered sky with one extra sign

Use the [twelve colour settings](../../record_ball/recovery/ports/README.md).
The replay regenerates the three signed sums at a on outcome 01,
which has weight 1/4, and checks them against the spare. The reference
calculation uses the exact port frame with the splitter's fixed reversal
of Y. The 66 squared overlaps between the resulting pure directions
have three classes. Six pairs give zero. The thirty declared edges
give (1+1/√5)/2 and the remaining thirty give (1−1/√5)/2. From any
zero pair to any third vertex one link is of each nonzero class.
These statements use the calibrated source identity. The
[archived count certificate](../../record_ball/recovery/ports/cover/README.md)
gives a cover with finite errors and alone cannot give exact ties.

Suppose again that equal overlaps in the tested classes imply equal
spatial distances, and distinct rays give distinct positions. Each
port has overlap 1/2 with O, so all lie at one radial distance D.
The dot products of the centre bearings within each of the three port
classes are then constant. The six means of the zero pairs have one
common squared norm a and one common mutual dot product b. Indeed
each comparison of two means uses two links from each nonzero class.
Their Gram matrix has eigenvalue a−b on the five-dimensional subspace
of zero-sum lists. Rank at most three forces a=b. All six means
therefore coincide at a vector m.

Every bearing u obeys u·m = ‖m‖². If m were nonzero, all bearings would
lie on one circle and none would be parallel to m, since the two members
of each pair are distinct. The five neighbours of u would have to lie
also in a second plane of fixed dot product with u. The intersection
line meets the unit sphere at most twice. Hence m = 0, so the zero
pairs are physically antipodal in bearing.

Now include just **+X**. Its measured squared overlaps with ports 0 and
3 are both 1/2, as is its overlap with O. The two opposite bearings
must therefore both have dot product d with the extra bearing.
This forces d = 0 again. Ports 8 and 11 supply a second such pair.

**One proper face would suffice.** Require one declared edge to be
shorter than D. Then every such edge joins equatorial points of common
positive bearing dot product c. At any vertex project the five
neighbours onto its tangent plane and normalize. Successive neighbours
in their declared five-cycle have dot product c/(1+c). Each shorter
turn has size β strictly between π/3 and π/2. Changing turn sign would
repeat a neighbour, so 5β is a multiple of 2π and β = 2π/5. Each
shorter-geodesic triangle has spherical excess 3β−π = π/5, one
twentieth of the round sphere. Adjacent faces are on opposite sides
since the two possible third vertices on a fixed edge are distinct.
There is one cover as the areas sum to 4π in unit radius.

If observers establish a proper area T on **one** of those physical
triangles, the [area implication](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L32)
gives A_H = 20T and Λ = 3π/(5T). In particular a calibration
T = 4²⁰² P★ ℓP² gives the stated Level 202 value. This uses the
aggregate area of one root region. Its descendants need not have
equal solid angles. Identifying this measured face with one root
region and establishing the aggregate in ordinary Planck units remain
physical premises. The [primitive incidence arithmetic](../../../../../../../Lean/Screen/PrimitivePortMetricAttachment.lean)
likewise requires a physical assignment before it converts a count
to an area.

## How to distinguish the outstanding distance premise

An interior model gives exactly the same raw signs. Map each home
table ρ to its positive square root, a unit vector under tr(AB) on
Hermitian two-by-two matrices. The centre I/√2 and each pure projector
have dot product 1/√2. Two pure projectors on different axes have
dot product 1/2. On the round three-sphere the radial length is then
πR/4 and the transverse one πR/3. All sign probabilities and their
optimized overlaps remain as above. With the **same proper area**
for the marked sphere, this alternative has twice the horizon area
and half the Λ. Its distance rule separates the tied records.

An independent spatial survey testing equality of these radial and
transverse ranges would distinguish the assignments. In particular
the two models predict a ratio of 1 versus 4/3, without choosing a unit.
In the port test with exactly opposite bearings, equal radial lengths,
and the two cross-distance cosines within ε of q, averaging the two
cosines gives q². Therefore q(1−q) ≤ ε. If q ≤ q_max < 1 independently,
then q ≤ ε/(1−q_max). Absent such control a very small shell can make
the cosine residual small too. Neither the declared sky settings nor
the sign probabilities establish the required physical distance error
bounds. The result leaves OW-28 open.

From the research repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_response/normalization
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Normalization.lean")
~~~
