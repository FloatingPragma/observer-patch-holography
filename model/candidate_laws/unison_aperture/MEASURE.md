# Weighing one of many signals

The [Aperture law](THEORY.md) specifies how to make the
signals. Here the question runs the other way. Which
measurements in the two deliveries recover a signal's
charge, energy, three response components and clock?
The final law remains open.

## 1 · Substrate

Each home reports its occupied share, signed share and
arrivals on each of its three ports. For each contact the
home also gives these sums.

- Number of paid pieces, service used, transferred share,
  current and the two fringe readings.
- Occupancy count, share at the higher address, summed
  energy, three analyzer differences and the two components
  of the summed clock phasor.
- Signed conversions, voltage before and after the mobile
  charges act, and nine calibration readings for the turn.

The [reader](read.py) checks both orientations. Comparing
signed conversions with the ternary reports checks the
source of each pair. The reader also compares the change
of charge with the current and conversions, and the gain
of total energy with the measured electrical work and
load cost. A real meter rounds to millionths, with error
allowance e = 0.5001 × 10⁻⁶.

There is a separate check through the parent's noisy
closing meter. Call the reported mobile charge Q, the
change in load since opening S and the measured divergence
D. For the entire history the reader reports the slope

    Σ Q (D−S) / Σ Q².

The signal contribution predicts one. With independent
closing noises of variance three, the numerator's noise
scale is the square root of three times the sum over
contacts and readings of squared differences in Q.
This conditioning uses the absence of feedback from that
noisy closing meter in these releases. The comparison uses
rounded Q. It is not the meter used to weigh a packet.

## 2a · Observer measurements and effective quantum fields

### When is a single carrier identifiable?

Use the [echo comparison](../unison_tally/meters.py)
and require complete ranging. Match the first challenge
and then the successive marks using the local interval
between the first two echoes. The unmarked opening
supplies no elapsed measurement. At each end of a proposed
step require one occupant of the reported contact and a
share more than 0.00001 from either endpoint.

- On one contact require one piece, a resolved transfer
  and no arrival at either home from this contact. The
  occupant must use the whole span. The finer timer does
  not enter this inversion.
- At a crossing require an arrival from the first contact,
  one piece there, one on the second and none on the third
  at that home. Use the finer service meter on the two
  pieces. Each duration and each transferred share must
  reach 0.0001. Orient the first toward the common home
  and the second away.

These tests use the single unit of service and strict speed
bound of the candidate. A signal in the interior must act.
If it reaches a home from the interior on one piece and
leaves with time to spare, its next piece is at that home.
No other signal can explain the only second piece. If an
arrival uses the last of the span, the two distinct
interior endpoint readings and the single departure on
the second contact must also be checked. The crossing
test uses the incoming and outgoing duration sum of one
within rounding. The second piece has a resolved positive
duration. A reversal splitting an edge fails the count.
Continue a track only through a unique occupied contact
at the common mark. Stop when the next comparison is
ambiguous. This argument concerns transport within the
declared rule. It supplies no lifetime after consent.

The two voltages G,H and signed transfer x require
G−H = q x. Test q in {−1,0,1} at tolerance 3e and
require a unique nonzero answer shared by the pieces.

### What constrains four unknowns?

Three known input doublets give the rotation R of each
local turn. Each input has one of the three unit analyzer
differences and the reader records all three outputs.
These nine pilot readings are apparatus. The signal's
own analyzer differences, energy and phase stay hidden
during the inversion.

On a piece let v = x/t and I = q t (G+H)/2. Both come
from the received records. Eliminating the closing energy
and imbalance from the [work identities](THEORY.md)
gives one linear equation in the opening readings,

    Pz − v U = −I (1−v²)/2.

Advance Pz by I and U by I v after this equation.
A change of row order keeps Px and reverses Py and Pz.
Each succeeding turn acts by its measured R. The energy
and all three components therefore remain affine functions
of the four unknowns before the first turn.

Use the first piece in each of three successive spans
and the second piece at the first crossing. With no
crossing, require a fourth single span. The resulting
four equations use neither the source split nor a
calibration from another sphere. A fifth equation, when
present, remains a check.

### How tight is the inverse?

The [interval calculation](inverse.py) writes the system
as A z = b with each coefficient enclosed using the meter
errors. Let C be the computed inverse at the midpoints
and z₀ its estimate. Discard singular midpoint systems
and inverse entries above 100,000 in magnitude. Compute

    D = 1 − C A,     r = C (b − A z₀).

Here 1 denotes the identity matrix. Let dᵢ bound each
absolute row sum of D and d their maximum. For d below
0.8 the system is nonsingular throughout the enclosure.
Indeed z−z₀ = r+D(z−z₀), so the maximum error is bounded
by max |rᵢ|/(1−d). Each component error is then bounded
by |rᵢ| plus dᵢ times this maximum. The reader uses
outward rounding and an additional allowance of 10⁻¹¹.
The midpoint is only a starting estimate.

Propagate the enclosure through M² = U²−P·P. Call a
weight resolved if it has positive lower bound and width
at most 0.02. Report the largest lower and smallest upper
bounds. A reversed pair rules out one common weight.
It is possible for a wrong model to yield a narrow formal
estimate. Check both ends of each span against the
withheld energy and analyzer differences and compare the
clock with the predicted complex phase. Test all measured
impulses as well.

### What if only one difference travels?

The [scalar control](witness.py) starts each turn with
only Pz. That difference is multiplied by the measured
zz entry of R and receives the same impulses. Fit initial
energy and Pz from the pair of equations with largest
certified determinant magnitude. Require compatibility
with positive energy at least |Pz| and with every remaining
transfer. An unresolved determinant leaves the test open.
Repeat on the erasing releases where this control should
work.

At a repeated contact, take successive windows with no
shared services and keep the same analyzer convention.
Subtract one of four reconstructed opening vectors from
the other three. A determinant interval excluding zero
rules out any fixed affine plane for those responses.
It does not rule out nonlinear codes or show that the
home has three independent directions of travel.

## 2b · Emergent consensus universe

### Which measurements come next?

The [forecast](forecast.py) takes the end of a resolved
window, the next pilot responses and opening voltages.
It has no input for the next current, durations, closing
voltage, energy, phase or destination. Require that no
other contact at either end holds a packet at the previous
mark. To forecast a crossing, require the same for the
two candidate exit ends, apart from the occupied contact.
A rival from farther away cannot cross a full intervening
contact in one span. Conversions join only after service.

Orient along the newly inferred Pz, requiring its magnitude
above 0.00001. Write d for the remaining share to the home
and F for the opening voltage times the signed charge.
The arrival energy is U₁ = U+d(F−d/2). Require positive
energy and positive squared arrival imbalance U₁²−B²,
where B² = M²+Px²+Py². The work is concave in distance,
so both endpoints above threshold exclude a turn on the
way. The time to the home is then

    d (U+U₁) / (Pz+√(U₁²−B²)).

Require that the bounds decide whether arrival precedes
the next mark. If so, choose the exit with strictly higher
signed opening voltage. Solve the [remaining transfer
equation](../unison_counterflow/WEIGH.md) with the
measured pressure. If there is no crossing use that
equation on the first contact for the full exposure.
Abstain on a possible reversal or unresolved endpoint.
Each predicted transfer interval must be narrower than
0.01 and a predicted exit must be positive at resolution.

Compare both transfers where applicable, the resulting
voltages, final energy and clock phase. Remove the known
unit energy and two opening phasors of any new conversion
at the final contact before comparing. The control omits
the transverse components in the elapsed interval.

### Can a receiver follow the clock for longer?

Take the longest unambiguous continuation after a verified
weighing with upper bound below one. Keep the earlier
weight. Compare the sum of twice the successive clock
angles divided by M with the sum of L M/B using the later
transverse analyzers. The two comparisons share the same
earlier calibration. The [clock law](THEORY.md) bounds
each turn by M/2, so the principal increment is sufficient
on this hypothesis. The phasors alone could hide extra
turns. A comparison of the two totals with the sum of L
tests whether the guide alone gives the clock reading.
