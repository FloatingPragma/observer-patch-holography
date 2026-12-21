# A guide that takes the recoil

[Unison Rail](../unison_rail/JUNCTION.md) leaves a
measurable impulse to explain. Two passages through a
pair of contacts, one in each direction, give the
guide two impulses with the same sign. Can a finite
instrument take them? **Yes, if it can change the
energy of the outgoing signal or catch it.** Unison
Anvil tests both outcomes. The final law remains open.

## 1 · Substrate

### What changes in the repair?

Keep Rail's strict conversions, unit charge, transfer,
brake, clocks and comparison with the Loom hand.
The [new rule](law.py) gives each home a local
instrument with three pressure channels. The same
instrument serves both signs. It starts with no
imbalance and with one unit of power R, equal to
one strict conversion. This reserve is supplied.

Write Q for its vector of differences and E for
its power. Use the same [two-row accounting](../unison_aperture/THEORY.md)
as the charge. The two diagonal entries of the
coherency matrix are (E±Q₃)/2. Its off-diagonal
entries are (Q₁±iQ₂)/2. Four times the determinant
gives R² = E²−‖Q‖². Between captures and releases
preserve R. The rule only needs Q and R².

Assign the three contacts to three unit response
vectors in local port order. The **three** setting
uses the three differences at a balanced splitter,
a splitter with a quarter turn and a direct counter.
The **flat** control uses three coplanar directions
spaced by 120 degrees. These are choices of apparatus.
No bearing in physical space enters the routing.

### Which impacts can the instrument pay for?

Take the exit chosen by Rail before computing the
response. Let u and v be the outward channels for
entry and exit. Write p and U for the positive
incoming difference and power. With incoming row
powers a and b the charge has m² = 4ab. At the
junction form

    P = Q − p u,     S = E + U.

The outward sign on u means the approaching charge
contributes −p u. For an outgoing difference y > 0
require

    √(m²+y²) + √(R²+‖P−y v‖²) = S.

Write L = P·v, D = S²−L² and
B = (S²−‖P‖²+m²−R²)/2. Both masses are positive.
Thus S > ‖P‖, D > 0 and B > 0. Squaring once gives
S √(m²+y²) = B + L y. The larger solution is

    y = (B L + S √(B²−D m²)) / D.

Use this branch when real and positive. To see the
choice of branch, the sum of the two square roots
is strictly convex in y. Its unconstrained minimum
occurs when both normal velocities agree, at

    y₀ = m L / (m + √(R²+‖P−L v‖²)).

The incident total obeys S²−‖P‖² ≥ (m+R)². On either real root the energy of the
charge is (S B ± L √(B²−D m²))/D, which is positive.
The other energy has B replaced by D−B in the
first term and the opposite sign on the root.
Indeed (D−B)²−(B²−D m²) = D(R²+‖P−L v‖²) > 0
and D−B is positive. The larger root
has nonnegative relative speed along the exit.
The [independent check](collision.py) bisects the
energy sum above max(0,y₀) and rejects unresolved
tangencies on replay.

When a positive exit exists, put Q′ = P−y v.
With V = √(m²+y²), the outgoing powers are
f = (V+y)/2 and ab/f. Apply the corresponding
reciprocal gain to the two rows. Pass it through
both halves of the [probe](../unison_aperture/watch/THEORY.md)
with zero duration. This changes neither clock
angle nor the charge invariant. The instantaneous
transfer pays V−U out of the instrument. The
ordinary electric work on either side is separate.

When there is no positive exit, keep P, S and the
charge at the home. The new R² is S²−‖P‖². The
new R is at least the sum of the two old weights
since EU + p Q·u ≥ Rm. Keep the number of captured
units and their net charge. No track continues
through this capture.

### Why does the isolated instrument fill?

Before any exchanges with other homes or releases,
sum all positive arrival and departure differences
by contact in a vector s. With response columns A
the instrument has Q = −A s, even after captures.
For three independent columns,

    E ≥ ‖Q‖ ≥ σₘᵢₙ(A) ‖s‖₁ / √3.

Here σₘᵢₙ is the least singular value. A bounded
instrument energy precludes an unlimited number of
passages above any fixed positive pressure. For
the planar control equal pressures can cancel.
The bound supplies no time to capture and assumes
no bound on the external electric drive.

### Can two instruments unload one another?

The **linked** rule adds an exchange at each
existing appointment before mobile transport.
Use its two local outward directions u and v.
The differences along these axes are a and b.
The two powers are E and F. Put T = E+F and
P = a−b in the orientation of the first end.
Both ends add the same scalar h to their outward
difference. The first gains work w, the other
loses w. Subtracting the old and new determinant
identities gives

    2 E w + w² = 2 a h + h²,
    −2 F w + w² = 2 b h + h².

Hence T w = P h. Besides doing nothing, the
solution is

    h = 2 T (E P − a T) / (T²−P²),     w = h P / T.

Equivalently, reverse the two normal momenta in
the frame where their sum vanishes. Replay checks
this using rapidities. The transverse differences
stay fixed in each local instrument. There is no
comparison of the transverse orientations across
the contact.

### Can a home give back the captured charge?

The **release** rule adds one attempt after transport
and new conversions. A home with n bound units and
no fresh capture can emit one. Use the same m as
the original strict split. The new reserve must be
1+(n−1)m. Require the previous reserve strictly above
1+n m. Use the majority sign, choosing negative on
a tie. In order of decreasing
signed voltage, try contacts with no mobile occupant
at the close before emission. Both ends can use a
previously empty contact. Break ties in port order.

Apply the same two-body solution with the entire
power and pressure of the home as S and P, using
the required new reserve in place of R. Take the
first positive solution. Emit at the home end of
the contact with fresh phases. The power and
pressure come out of the instrument. No unit
of charge is created, and no particle identity
or elapsed time during capture is inferred.

## 2a · Observer measurements and effective quantum fields

### Can one home reconstruct an instrument?

Before the first capture let W be the cumulative
gain of power at the home. Include every incoming
power less every outgoing one. For a linked home
also add the signed work from its partners and
subtract their h values from the corresponding
entries of s. The measured impulse total gives
Q = −A s. Write x,y,z for the mutual cosines of
channels (0,1), (1,2), (2,0). Eliminate Q and E.

    2 W R − 2 s₀s₁ x − 2 s₁s₂ y − 2 s₂s₀ z = s·s − W².

Four readings can now determine the four unknowns.
Use consecutive active readings, each with a
landing or a resolved partner exchange. Count
unresolved partner terms in the error even at
a quiet mark. The [reader](pressure.py) uses the
first four-row window whose [interval inverse](../unison_aperture/inverse.py)
gives positive R and widths at most 0.02. Freeze
that solution. The determinant of the response
Gram matrix is 1+2xyz−x²−y²−z². A strictly positive
lower bound requires three independent channels
under this model. An interval containing zero
leaves the planar alternative open.

At the next mark with exactly one arrival, expose
only partner exchanges, entry, offered exit, p and U.
Use the previous W and s, updated for those partner
exchanges. In the scattering equation use

    m² = (U−p)(U+p),     B = m² + (R+W) U − p (A s)·u,
    L = −(A s)·v − p u·v.

These use only the fitted cosines. Predict capture
when no positive root is possible. Predict y and V
when the positive root has width at most 0.02 and
is separated from zero. Otherwise abstain. A prior
capture ends the comparison. This tests the response
given the offered exit. It leaves the choice of
exit untested.

### Two ways to weigh the charge on a fresh instrument

Use the isolated instrument, its first arrival
and just one departure. Once R and c = u·v
have been calibrated, the [pressure reading](weigh.py)
uses only p and y. Write

    J² = p²+y²+2c p y,     W = J² / (√(R²+J²)+R).

The charge loses W. Since U²−V² = p²−y², at
nonzero W one gets

    V = ((p²−y²)/W − W) / 2,     m² = V²−y².

Alternatively hide both differences and use just
the total powers U and V. Now W = U−V. Eliminating
p² gives

    y² = W (R−V) − c p y,     0 ≤ p y ≤ U V.

This bounds m² = V²−y² tightly near c = 0. For the
planar control the product bound can be too broad.
Neither calculation uses a clock. Both share the
calibration and the assumption of an elastic exit.

## 2b · Emergent consensus universe

This instrument can measure the rank of a response
and still leave the geometry open. A rotation about
the shared normal at either end changes no term
in the pressure exchange. Even many exchanges cannot
supply this missing comparison of frames. A change
of transverse orientation around a loop can therefore
be invisible. The two charge clocks still measure
[guide time](../unison_rail/THEORY.md) between a
creation or release and the next capture. Extending
that time to all measuring devices is a separate
physical premise.

### Can an unobserved exchange sign become visible later?

Give a travelling signal and both of its probes a
common minus sign after any service. Its power,
difference, fringes and determinant magnitude stay
fixed. So does the overlap with each probe. The
[order of service](../unison_aperture/law.py) uses a
separate elapsed phase which the sign leaves unchanged.
The next turns and reciprocal gains commute with this
change. The [probe generator](../unison_aperture/watch/bridge.py)
uses only row overlaps, so the subsequent probes
keep the common sign. Induction preserves all these
equalities. At capture the instrument retains only
powers, differences and counts. A later emission
has no access to the sign either.

Consequently even a relative rule that assigns
this common sign to selected histories of exchanges
cannot be identified through these meters. This
excludes this sign test on this interface. A
comparison of two coherent alternatives before
summing intensities could break the argument.
