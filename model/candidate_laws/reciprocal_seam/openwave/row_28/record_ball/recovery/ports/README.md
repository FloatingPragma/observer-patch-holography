# Do twelve port readings cover one sky?

[Two returns per bearing](../../../horizon_response/normalization/pulse/area/bearings/README.md) give a conditional area comparison on an interior shell. The [twenty optimal labels](../../../horizon_response/normalization/pulse/area/README.md) alone yield no absolute area.

The [archived corrected counts](cover/README.md) give one cover directly without the calibrated angles. The raw colour differences fold on fifteen edges.

[Five detector bins](marker/README.md) use the colour signs to locate a pulse on two local contacts. The [booking and pulse comparison](turn/README.md) separates two fixed sky drawings and checks what happens under a common rotation.

**The colour signs at observer 0 cover a unit sky once. The weak comparison of the same port pairs covers it seven times** if each face uses the shorter great-circle arcs. Even changing the interpolation cannot give a one-to-one weak sky while respecting the fivefold turn about one port. This tests two readings of a local cell. Relating its twenty angular faces to the twenty root regions of the physical screen requires an independent comparison.

[Question](DESIGN.md) · [Signed counts and 66 echoes](record.json) · [Reader](read.py) · [Controls](test_ports.py) · [Scalar arithmetic](Ports.lean)

## Bring a port setting to observer 0

The [balance experiment](../README.md) uses the path a–b–j with
a = 1597151118 (observer 0), b = 1597151106 and j = 1597150785.
The first reserve c = 1597150787 shares a link of flux −1 with j.
Both Level 202 surveys of release `20261203-electric-seams-v1` have
this path. The receipt gives the manifest and port hashes. The following
comparisons are simulated on these contacts. The parked field, local
colour frames and phase changes, one reference line, pure copies, settings,
timing, detectors and later comparison of outcomes are supplied.

At j prepare the positive colour eigenline of just port 0.
Generate the other eleven preparations with the
[paired chart turns](../../../../../coupled/joint_structure.py#L57-L108).
At a port use exponent 12 and at its opposite use −12 in units of π/30.
The complete list of words in the receipt starts with the empty word.
Each step permutes the twelve lines. At most three paired turns suffice.
The preparation at j changes with the word. All subsequent operations
and measurements at a are fixed. The same port words transport the weak
projectors. The common port frame is declared in the
[specification](../../../../../SPEC.md).

### From three colours to two local signs

All three colours carry one charge third. In this section use 0,1,2
for the three colour indices. For the normalized real port direction n,
the colour projector is (I − nnᵀ − i[n]×)/2, where [n]× takes the
cross product with n. In a fixed local frame transform a column (x,y,z)
to ((x+iy)/√2, −z, (−x+iy)/√2). With c initialized in colour 0, map
the three basis vectors at j respectively to

    |00⟩,    (|01⟩ + |10⟩)/√2,    |11⟩.

Inserting the projector gives the product of two identical sign
preparations with mean vector (n₁,−n₂,n₃). The reversal is a fixed
choice of handedness. This identity concerns the special three-colour
input family. A general input gives a correlated pair.

Here is a direct construction using the
[exchange terms](../../../../../electric.py). Write S for the swap.
Conjugate by D = diag(1,a,b) on j alone for each of the four sign pairs
a,b. The four conjugated swaps commute. The sum weighted by a/4
cancels every entry except 01 ↔ 10. Thus four exchange angles aθ/2,
taken modulo 2π, realize exp(iθX) on that pair and the identity elsewhere.
Use local permutations to apply this with θ = π/2 to 20 ↔ 11.
Then take θ = π/4 on 01 ↔ 10. A phase −i on colour 1 of c cancels
both factors i. The reader checks each term at the actual initial flux.

### Independent check at home

Prepare a,b by the same π/2 exchange as in the balance experiment
with a fixed phase i on a's second colour. This gives the antisymmetric
pair up to a phase. Put a phase i on b's second colour, exchange b,j
through π/2 and read both in the first two colours. The 01 result projects
onto the antisymmetric line. Contracting this line with the pair sends
the j sign preparation to a with amplitude of magnitude 1/2.
Observer 0 can therefore compare its own three signed sums on 01 with
the independent signs at c. Their means agree on all twelve settings.

All four outcomes are retained. The 01 and 10 probabilities are each
1/4. The 00 and 11 weights are (1 ± n₃)/4. The sum of the four home
tables is I/2. Thus there is no dependence at a on the port word before
disclosure. On 01 the accepted table is rank one with weight 1/4,
on the last ray of the [continuation chart](../README.md).
Randomly reversing the phase on j's second colour and discarding
that choice leaves only the Z component. All twelve lengths fall below
0.86 and the angular comparison fails.

## What can the weak instrument actually read?

The weak levels have charges 0 and −3. Off-diagonal signals between
different final electric changes cannot be combined in the
[held comparison](../../../../../coupled/ELECTRIC_READERS.md). Use a
separate commissioned weak identity comparison at the receiver of a
booked visit. Grant an equal identity pair on that block with opposite
reference charges and a projection back onto it. These are extra
preparation and detector settings. Apply the two opposite π/2 turns
on ports i and j during **one** visit, with no intermediate read or
free step. Resolve the two diagonal combinations and the two changes
of charge separately at return. If W is the product on that block,
the four probabilities are

    |tr W|²/4,   |W₀₀−W₁₁|²/4,   |W₀₁|²/2,   |W₁₀|²/2.

For the native rank-one weak projectors Q, the product is
(I+(i−1)Qⱼ)(I+(−i−1)Qᵢ). Its trace is 2 tr(QⱼQᵢ).
Thus if the first reading is p the weak dot product is 2√p−1.
This inversion uses just the zero-change return and its denominator.
No transverse weak sign is inferred from a single stock after losing
its flux label. The full apparatus is a prediction on the held block,
separate from the archived detector settings.

## How often is each direction counted?

Form the two Gram tables independently. Each first face fixes a basis
up to overall rotation and reflection. Use the 30 registered edges
and their 20 triangles. For the colour signals adjacent directions
have dot product d = 1/√5. In the weak table d = −1/√5.
The [two cell frames](../../../../../../../experiments/joined_seam/current_epoch.py#L33-L50)
give these values exactly by normalization and conjugation of √5.
The [arithmetic](Ports.lean) uses 5d² = 1. A dot product error below
1/√5 distinguishes the two signs. In the weak return itself the two
possibilities differ by 1/√5, giving a midpoint tolerance of 1/(2√5).

The angle of two outgoing shorter arcs at a vertex has cosine
(d−d²)/(1−d²) = (5d−1)/4 by projection on the tangent plane.
The areas of the three lunes of a spherical triangle with angles
α,β,γ are 2α, 2β and 2γ. Their sum covers one hemisphere in area
plus two extra copies of the triangle, giving α+β+γ−π for the area.

| Reading | Interior angle | Area per triangle | Sum over 20 |
|---|---:|---:|---:|
| Colour signs | 2π/5 | π/5 | 4π |
| Weak return | 4π/5 | 7π/5 | 28π |

These are covering counts. The colour convex hull contains the origin
and its triangular faces project radially to a partition. Orient the
abstract faces consistently. For each triangle the determinants of the
two original frames have the same sign, as verified independently in
the tests. Equivalently, all faces are related by proper chart rotations
on both frames. Every local interior covering therefore has one sign
in each chart. Crossing a generic edge loses one contribution and gains
one. Away from edges the multiplicity is constant and equals the area
sum divided by 4π. As a control solve for positive coefficients of
each test direction in the three rays of each face. Four checks in the
receipt and 128 further directions give one and seven without using
any area calculation.

### Would a different interpolation rescue the weak directions?

Keep the same labelled poles and require the entire sky correspondence
to carry one native chart turn about the pole into the other. On the
colour sphere this generator advances azimuth by 2π/5. On the weak
sphere it advances by ±4π/5, from the paired projectors or the
[turn test](test_ports.py). Choose coordinates at each pole.
The map preserving polar angle and multiplying azimuth by ±2 has this
symmetry and degree ±2. Any other continuous map with these pole images
and the same symmetry has degree differing by a multiple of five.

Indeed take a meridian joining the poles. Its image can be deformed
to that of the reference map with both endpoints fixed because the
sphere is simply connected. Repeat on its four rotated copies. Extend
the boundary deformation over each of the five closed sectors by using
a thin collar of the boundary and shrinking the old map into the interior.
Afterwards both maps agree on all sector edges. Gluing their restrictions
on one sector along that boundary with the second orientation reversed
gives a sphere map of integer degree. The other four differences give
the same integer by rotation. Adding gives the claim. Neither +1 nor −1
is congruent to ±2 modulo five. Thus even curved edges cannot give
a single cover in this symmetry class. Relabelling ports independently
or abandoning the rotation comparison changes the question.

## Test one refinement

On the first triangle, 0,1,5, mix the two settings of an edge equally.
For the same edge twice the joint odd probability including both 01
outcomes is 0.0043186438. On adjacent edges it is 0.0064779657.
These are inferred on independent copies from the three signs.
The conditional vector is the mean m of the two end directions and
the joint odd probability with a second edge n is (1−m·n)/64.
Normalizing by the same-edge reading gives a dot product 0.8090169944.
The central triangle from these normalized means takes 0.2862457352
of its parent, exceeding one quarter.

That discrepancy applies even without choosing a midpoint algorithm
if the parent and child boundaries follow shorter arcs, one new
vertex sits on each edge, and their labels respect the cell rotations.
The half turn exchanging the endpoints fixes the child's edge vertex.
Only the spherical midpoint on that short edge is fixed. Thus all three
midpoints are forced. An [equal-area assignment](../screen/README.md)
is possible with curved interior edges.

These results fix a local colour comparison and exclude one candidate
for an angular identification. Any common positive radius preserves
all the probabilities. The proper area of a marked region on the
same physical light front, and its correspondence with the addresses
of the Level 202 census, remain open.

From RER, append `--mounted` and the release observations directory
to check the two surveys.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.ports
python3 -B -m "$m.read"
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/ports
cd Lean
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/ports/Ports.lean
~~~
