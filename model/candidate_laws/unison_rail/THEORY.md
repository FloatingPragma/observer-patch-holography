# Which turns let both clocks measure a journey along a contact?

On [Unison Rail](README.md) every turn of the mobile
charge transmits or reflects the two beams. The parent
hand still makes the full unitary turn. This restriction
is necessary and sufficient in the class below. There
is no corresponding uniqueness claim for OPH. The final
law remains open.

## 1 · Substrate

Use [Aperture's strict conversions](../unison_aperture/THEORY.md),
opposite charges, routing, service, work exchange and
[axial brake](../unison_aperture/stop/README.md).
Keep the [two clocks](../unison_aperture/watch/THEORY.md).
Change one operation. At a free turn T on a contact send
the first beam to the output with greater intensity for
a unit input on that beam. Send the second to the other
output. Transmit both on an exact tie. Unitarity makes
the preferences complementary away from a tie. The
[rule](law.py) uses the permutation with phases one.
This also maximizes the sum of the two selected output
intensities. The received pilot measures the operation
on a charge. The unmodified hand acts on the rest of
the repair.

Write out one service in pieces i. The local duration
and transferred share on a piece are tᵢ and xᵢ. Put

    Lᵢ = √(tᵢ²−xᵢ²),     M = 2 |det A|,     B = 2√(a b).

Here A is the two-row signal matrix with row powers a,b.
For positive powers the charge's transverse analyzer
differences satisfy B² = M² + Px² + Py². The electrical
update multiplies one row by a real gain and the other
by its reciprocal. This preserves both B and M. It also
preserves orthogonality of the rows. A reversal of the
row convention preserves the same quantities. The first
clock advances clockwise by φ and the second advances
counterclockwise by θ. The [meter identities](../unison_aperture/watch/THEORY.md)
on one piece are

    θᵢ = M Lᵢ / B,     φᵢ = M θᵢ / 2.

### Necessity and sufficiency

Consider a fixed unitary acting on the rows, independent
of beam powers. Require θᵢ = Lᵢ for every incident signal
with orthogonal rows, including unequal positive powers,
and every subsequent nonzero timelike piece. This forces
B = M after the turn. Equivalently the outgoing rows
must be orthogonal. Their inner product up to conjugation
is the off-diagonal entry of T diag(a,b) T†, namely

    (a−b) T₁₁ conjugate(T₂₁).

For unequal powers one entry in the first column must
vanish. Unitarity leaves only transmission or reflection
with possible phases. Conversely all these turns preserve
orthogonality. Since the source rows are orthogonal,
induction gives B = M throughout every admitted history,
including holds and crossings. A rest calibration of
one clock is one radian per span. For the other it is
M/2. Their readings after that calibration both give

    τ = Σᵢ Lᵢ.

This is proper time in the specified piecewise guide
description. It uses straight segments with the recorded
duration and share change, in units where a whole
contact costs one echo interval each way. A rest span
has length one in these time units. The clocks do not
establish an independent spatial interpretation of
fractions of a contact or motion in a continuum.
Aperture permits mixing and fails this equality in
general. Its internal clock has a different law.

## 2a · Observer measurements and effective quantum fields

### Can a home weigh the charge with just two voltage readings?

First establish an isolated release from an observed
hold and one whole piece on the same contact. Let G,H
be the two readings of the electric meter just before
and after the charge acts. Use units with |q| = 1.
Set x = G−H and F = (G+H)/2. Work in the orientation
multiplied by q. Thus x is the signed charge transfer
and P is q times the longitudinal power difference.
The [work rule](../unison_aperture/THEORY.md) gives

    U′ = U + F x,     P′ = P + F,
    x = (P′+P)/(U′+U),     U²−P² = M².

At release P = 0 and U = M. No permitted turn creates
a difference from equal powers. Consequently

    M = (G+H) (1−(G−H)²) / (4 (G−H)).

Neither the voltage sign convention nor the polarity
affects this answer. A vanishing drop cannot weigh
the charge. The inverse needs the preparation and
one whole service. It takes no phase, power, analyzer,
fine timer, initial hand choice or measured velocity.

Two other readings check it. During braking the field
gains W = (H²−G²)/2 from the charge. With incoming
longitudinal difference p and a final stop, the energy
relation gives (M+W)² = p² + M². Thus the independent
[brake reading](../unison_aperture/stop/read.py) is
(p²−W²)/(2W). During the following stationary interval
the first phase gives 2φ per whole span for the weight.
These comparisons concern three distinct intervals.

### What if there was no stop?

Use two successive whole pieces on one contact. Write
x,y for the voltage drops and F,J for the means.
If the drops have opposite signs reverse x and F.
A reversal within either piece would have split it.
At a nonzero intermediate momentum the directions
therefore determine the intervening reflection.
At zero intermediate momentum either choice works.

At the common boundary the energy U and reoriented
momentum P satisfy

    P = U x + F (1−x²)/2 = U y − J (1−y²)/2.

For distinct x,y these two linear equations determine
both unknowns. Read M = √((U−P)(U+P)). After the second
span the energy and momentum are U+J y and P+J. This
gives the inputs for a later [electric forecast](read.py)
without observing either beam or a clock phase.

## 2b · Emergent consensus universe

The tests use separate home marks and local echo
calibrations. Matching crossovers concatenates pieces
of the same carrier. Different local readings have to
agree on the same contact. No global repair index
sets the time unit. The clock uses a supplied service
and two specified couplings. Other apparatus and the
conversion into seconds remain open.

There is an exact loss of information. With orthogonal
rows the reciprocal probe and its diagonal control
have identical generators. A description using two
nonnegative powers, the permutation and scalar phases
can reproduce the readings. Neither sign of a spinor
nor a phase from exchanging two identical charges is
distinguished. There is also no experiment here to
identify electric or time units with laboratory units.
These measurements alone cannot identify an electron
or determine its mass in MeV.
