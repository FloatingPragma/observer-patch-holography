# What can two turns predict about the third?

Unison Anvil corner changes how the test beam in
[Unison Anvil coherent](../interference/THEORY.md) compares
two pressure instruments. This is an experimental law. The
final law remains open.

## 1 · Substrate

Each home has three ports in cyclic order. Write eᵢ for
its ith analyzer. At entry x and exit y use the quarter
turn from −eₓ to eᵧ. The extra rule applies across the
contact from y to the next entry l. When expressed in the
departing frame, the new eₗ is −eᵧ and the other two axes
are exchanged in cyclic order. The matrix takes

    (eₗ, eₗ₊₁, eₗ₋₁) to (−eᵧ, eᵧ₋₁, eᵧ₊₁).

Indices wrap modulo three. This is a proper rotation and
reading the same contact backwards gives its inverse.
Returning to the same instrument keeps its frame. Capture
ends the comparison. Emission starts a new pair of probes.
The alternative in the parent law just matches port labels
everywhere. Both preserve the same recoil and electrical
rules. The new comparison is a choice of apparatus.

## 2a · Observer measurements and effective quantum fields

### What is measured?

Use a single mobile charge in the interior of a guide.
The reference and test taps are complex numbers. Multiply
the second by the conjugate of the first to cancel the
clock phase. Write T for the result. The first column of
the signal has power f, the second g. Let z be the unit
vector in the test probe. From the parent readout,

    T = 2 f z₁ / [f + g + (f − g) |z₁|²].

The total power and signed difference give f and g up to
interchange. For each assignment set r = g/f. Solving
the quadratic for the root in the unit disk gives

    z₁ = (1 + r) T / [1 + √(1 − (1 − r²) |T|²)].

The other check bisects the original magnitude equation.
Its derivative in magnitude has the sign of
f + g − (f − g) |z₁|², positive for f,g > 0. Keep the
enclosure of both methods and retain both assignments.
The scalar of a turn product acting on (1,0) is Re z₁.

At the opening let ρ = Re T. Subtract the numerator's
real part from the denominator. The result is
f |1 − z₁|² + g |z₂|². The denominator is at most twice
the higher power. Thus the distance from the reference
is bounded by

    ε = √[2 (1 − ρ) (E + |p|) / (E − |p|)],

where E and p are total power and signed difference. A
unitary preserves this error. Keep anchors with lower
bound ρ ≥ 0.99999, positive lower beam power and upper
bound ε ≤ 0.2. All bounds start with the rounding of the
delivered readings. They describe instrument resolution.
The contacts can share instruments and charges.

### Which directions can the records distinguish?

Let u and v be successive unit turn axes expressed in one
frame. The quarter turns have unit quaternion forms
(1,u)/√2 and (1,v)/√2. Their product has scalar
(1 − u·v)/2. Each measured scalar interval W therefore
allows

    d = u·v in 1 − 2 (W + [−ε, ε]).

Keep the union over beam assignments. Group by which of
the two other ports was used on each side of the common
guide. Fit one d per group by intersection across the
training passages. This assumes a common comparison for
each group. It leaves all four entries of the resulting
matrix D free. There is no fit to the next turn.

For three axes u,v,w and e = v·w the scalar is

    [1 − d − e − w·(u + v×u)] / √8.

The component of u + v×u along v is d. Its perpendicular
component has length √[2 (1 − d²)]. The perpendicular
component of w has length √(1 − e²). The exact range at
fixed d,e over unconstrained relative twists therefore
has center and radius

    C = (1 − d − e − de) / √8,
    R = √[(1 − d²)(1 − e²)] / 2.

Both extrema occur by aligning or opposing those
perpendicular components. Evaluate over the learned
intervals and enlarge by ε. A whole interval below −1/4
predicts reversal. Above −1/4 it predicts ordinary motion.
Otherwise retain a tie. A steerable charge must also be
free of a brake or hold. Disabling steering leaves the
ordinary pilot in control regardless of this sign.

The [reader](forecast.py) combines the first turn's two
clock phases with the duration, distance and voltages on
the third outgoing leg. It uses the parent
[flight calculation](../interference/balance.py) for
both possible destinations. The next opening voltage
and ordinary pilot are inputs. It scores the held
arrival, pressure, power and duration and then weighs
again using electric work. A mechanical comparison at
the actual end cannot redeem a wrong forecast.

### Can a smaller memory imitate the comparison?

Yes. Consider just the two choices at each bend. Use an
incoming ordered basis (−eₓ,eₓ₋₁,eₓ₊₁). The outgoing
basis is (eᵧ,eᵧ₊₁,eᵧ₋₁). Each of the two allowed quarter
turns takes the first basis to the second, column by
column. The link rule identifies this outgoing basis
with the next incoming one on a through flight. On an
immediate return the incoming basis instead reverses its
first column and interchanges the other two. Call this
involution J.

In incoming coordinates the two turns are the normalized
integer quaternions (1,0,0,1) and (1,0,−1,0). Begin with
the identity word. Append the chosen letter on the right.
On a return, first replace (a,b,c,d) by (a,−b,d,c).
This is conjugation by J on the vector part.

To verify the recursion, let D₀ be the first incoming
basis, with its columns changed by J for an odd number
of returns, and Q the accumulated laboratory comparison.
The incoming basis at each bend is the rotation of D₀ by
Q. If the letter is L, the next physical turn acts on the
left by the conjugate of L in that basis. Cancelling Q⁻¹Q
leaves right multiplication by L in D₀ coordinates. A
return changes D₀ by J while leaving Q unchanged, giving
the stated conjugation. This proves the update by
induction on successful crossings. Its domain requires
a return on the outgoing contact or onward passage to
its other end.

The scalar alone sets the sign. To reproduce the taps
also retain the first entry and parity of returns, the
accumulated guide time and the existing signal readout.
The local rule needs to distinguish a return from a
through flight. The [implementation](local.py) uses the
last home for this test.

For the sign alone the two through letters reach 48
primitive integer tuples. Partition first by sign
(negative versus the rest) and then by the current class
and both successor classes. Depths zero through four
give 2, 8, 29, 43 and 48 classes. Thus any deterministic
reader required to give this sign for **all** such words
needs at least 48 states. Returns keep the same set
closed. This bound concerns the sign transducer, not
the whole instrument or words realized on a given
booking. The two explanations tie on this observable.

## 2b · Emergent consensus universe

Under the orthogonal analyzer convention the two first
axes are eᵧ×eₓ as x visits the other ports in cyclic order.
Their cross product is eᵧ. The two second axes are
−eₗ×eⱼ with cross product eₗ. For an orientation preserving
comparison the two by two determinant identity gives

    det D = (u₀×u₁)·(v₀×v₁) = eᵧ·eₗ.

This inference requires one common comparison in these
local bases and the association of the analyzers with
the pressure directions. The fit itself does not impose
that association. A pressure calibration whose intervals
include the orthogonal solution tests its compatibility.
It cannot by itself identify the transport of the probes.

### Can a single contact pass this test on its own?

As a separate exploratory check, repeat the intersection
using only repeated readings of one contact at a time,
within one release. Reverse journeys transpose D. Each
turn axis changes sign as the path reverses, leaving
their dot product unchanged. If the normals are opposite,
D must be an orthogonal reflection. Equivalently

    D = [[a,b],[b,−a]],     a² + b² = 1.

Test the intersections for each repeated entry and both
equalities, retaining disjoint intervals. For each
surviving rectangle the range of a² + b² is an interval.
Check whether it contains one. Rejection excludes that
fixed comparison even with freely chosen twist. Passing
only establishes interval compatibility.

An independent bound drops the hypothesis of opposing
normals. Every row and column of D has norm at most one
by projection. For instance D₀₀² ≤ 1 − D₀₁² and also
D₀₀² ≤ 1 − D₁₀². Tighten each entry from its two
neighbors before bounding the determinant. An upper
bound below zero requires an obtuse angle in the stated
model. A lower bound above −1 independently rules out
opposition. Both tests use the same taps.

### How much geometry follows?

One possible geometry for the ideal comparison uses a
Euclidean ball at each home and three thin open tubes
along its positive axes. Use a ball of radius 1/8, tubes
of radius 1/32 and axial coordinate between 0 and 5/8.
Across each contact identify points by translating one
unit along the departing axis and applying the link
rotation to the new coordinates. The overlap is exactly
the tube segment from 3/8 to 5/8. No third chart meets
that overlap. This gives a flat three dimensional
neighborhood of the guides with unit center distances
along them. Supply the static metric −dt² + dx² in
these charts with t in local echo units. It is an
admissible description of the guided intervals.

A five or six step turn around a face need not develop
to a closed curve in a single Euclidean chart. The
[atlas check](atlas.py) finds rotation traces 1 and −1
and squared translation lengths 1 and 2 respectively.
Those loops need not contract in the tube neighborhood.
Such holonomy gives no measurement of local curvature.

For instance in the middle of one tube replace the
unit lapse by 1 + α χ(x,y,z)(y²+z²) for sufficiently small
α and a smooth cutoff supported inside the tube, equal
to one near the center of the selected segment. All
values and first derivatives of the metric on the axis
remain unchanged. The transverse second derivatives of
the lapse change, hence so does the time-transverse
curvature there. The guided readings do not fix that
curvature, propagation outside the guides or the
behavior of independent clocks. An independent
transverse measurement is still needed.
