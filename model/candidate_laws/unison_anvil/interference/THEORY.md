# A relative phase that changes the next collision

The ordinary [Anvil instrument](../THEORY.md) cannot
detect a common sign on a signal and its probes. Unison
Anvil coherent gives one probe a different path through
the same apparatus and lets the comparison act on the
charge. It is an experimental law. The final law remains
open.

## 1 · Substrate

### Which operation compares two pressure channels?

Keep the three channels and the release rule. Label the
direct difference and the two balanced differences by
their two by two Pauli matrices, in the order X, Y, Z of
[the instrument](law.py). The association of these
analyzers with the pressure channels is a design choice.

For an arrival at port i and departure at port j, let
a be the negative of axis i and b the positive axis j.
They have unit length and are perpendicular. Write
A₀ = a·σ, B₀ = b·σ. Project the two readings of A₀
onto the like readings of B₀. The sum of the products
of the positive projectors and the negative projectors is

    T = (I + B₀ A₀)/2,     T†T = I/2.

Use the unitary polar factor U of T. It maximizes
Re Tr(V†T) over unitary V. Indeed T = U/√2, so the real
trace reaches its maximum only for V†U = I. This choice
keeps a phase relative to the reference. Comparing the
intensities of the two eigenstates alone would leave
their phases free.

Since B₀ A₀ = −i(a×b)·σ, the comparison gives

    U = [I − i(a×b)·σ]/√2,     U A₀ U† = B₀.

Multiplication gives U² = −i(a×b)·σ and U⁴ = −I.
The conjugated analyzer returns after four steps. The
amplitude returns after eight. With V using the third
port in place of j, U² and V² anticommute. Hence
V²U²V²U² = −I and V⁴U⁴ = I. Commuting phase factors
for those same operations cannot distinguish the two
orders.

### Which amplitude travels?

Use the two direct and dual pairs already on
[the mobile charge](../../unison_aperture/watch/THEORY.md).
Before this change their generators coincide for
orthogonal beams. Write A for the signal matrix and
c = |det A|. In either pair the direct and dual vectors
have the form

    s = exp(iθ) A z,     r = i c exp(iθ) (A†)⁻¹ z.

At creation or emission both pairs have z = (1,0).
Keep this reference in the first pair. In the other,
apply U to z at each successful crossing. Equivalently,
apply A U A⁻¹ to s and (A†)⁻¹ U A† to r. This rule
introduces a coupling. The parent law does not force it.

For a piece of service let H be the signal after the
first half gain and L the [guide interval](../../unison_rail/THEORY.md).
The two exchange generators use K = L H H† / c because
the rows are orthogonal. Substituting H for A gives
K r = i L s and −adj(K) s = i L r for **every** z.
Thus both pairs gain the same phase L even when one has
changed orientation. The real gains and common row
turns only change A. This proves that the ordered
product of crossings may act once at the end of the
service. Capture discards both probes.

### Which phase affects the motion?

Call the reference vector s and the other direct
vector t. Before the next unrestricted turn compare

    (‖s−t‖² − ‖s+t‖²)/‖s‖² = −4 Re z₁.

Here z₁ is the first coordinate of the test vector in
the signal basis. The identity uses the orthogonal
columns of A, which starts diagonal and experiences
only gains and permutations. Take the other output of
the free turn if the difference exceeds one reference
power. Otherwise use the usual output. The possible
positive differences are 2, 2√2 and 4 reference powers.
The brake and the hold take precedence. The blind
setting runs the same instruments with this feedback
disabled. A common sign on both probes remains invisible.

### How much memory would imitate this?

Represent a product of the comparisons by a primitive
integer tuple (w,x,y,z), normalized by its Euclidean
length, for w I − i(x X + y Y + z Z). The six generators
have w = 1 and one signed coordinate ±1. The
[integer calculation](routes.py) starts at the identity
and closes under left multiplication, dividing by the
positive common divisor. It obtains 48 tuples. Their
normalized scalar parts are 0, ±1/2, ±1/√2 and ±1.
Opposite tuples give the same three analyzer directions.

For unrestricted words over these six inputs, group
tuples first by the output choice and then by the
output choices after each continuation of length at
most one and two. [The enumeration](table.py) finds
2, 34 and 48 classes. Therefore any deterministic
machine that answers **all** these words needs at
least 48 distinguishable internal settings. This says
nothing about which words one booking can produce.
It counts only the orientation register.

To imitate the probes, keep the guide interval sum
and one tuple per charge. Its first column is
(w−iz, y−ix) divided by the tuple length. The two
expressions for s reconstruct both direct taps. No
dual vector has to evolve. The scalar sign alone gives
the same steering as the power comparison. This
construction proves equivalence for arbitrary admitted
histories in exact arithmetic. The replay tests the
actual finite readings.

## 2a · Observer measurements and effective quantum fields

At each occupied contact start with all orientations
compatible with the previous counts. New emissions
and conversions supply the identity. At a single
crossing the arrival and departure ports give the
generator. Surviving occupants can retain their old
orientations. Include possible changes of contact
at a vertex. When a home reports several landings
in the service, admit the whole group for affected
survivors. A charge cannot traverse a whole contact
after reaching an end in that service. The procedure
can retain excess alternatives. It assigns no hidden
identity.

On a clear contact predict steering only if all
remaining possibilities give the same strict sign.
If the two column powers are f and g, the second
normalized tap times the conjugate of the first is

    2 f z₁ / [f + f |z₁|² + g (1−|z₁|²)].

Allow either assignment of the measured powers.
Check both quadratures after predicting the next
motion.

### How does the second home weigh the same charge?

Use an isolated crossing at B from A toward C.
The two clock advances φ and θ give m = 2φ/θ
in the calibrated units. On the outgoing piece let
v be transferred share divided by duration. Let J be
the signed mean voltage times charge and duration.
The end power E and pressure p follow from the
[work and flow relations](../../unison_rail/THEORY.md).

    D = √[m²/(1−v²) + J²/4],
    E = D + Jv/2,     p = Dv + J/2.

Indeed D is the average power, the average pressure
is Dv and the power change is Jv. Substitution gives
E²−p² = m². Neither beam power enters this forecast.

For a candidate direction let d be the remaining
share to its endpoint and F the opening voltage
in that direction times the charge. Before any
reversal the work and arrival readings must be

    W = d(F−d/2),     Y = √(p²+2EW+W²),
    t = d(2E+W)/(p+Y),     arrival power = E+W.

Require positive final power and strictly positive
Y². The power is concave in the distance, so it
stays above m throughout this leg. Require both
directions to give t below one and widths at most
0.02 in both impact readings. The test commits to
one of two different landing homes.

After the prediction, let G,H be the opening and
closing voltages in the receiving report. For one
piece the work is W = (G²−H²)/2. Two measured
pressures p,Y now give

    E = [(Y−p)(Y+p)/W − W]/2,     m = √(E²−p²).

This inversion needs neither clock, duration nor
total power. Abstain at unresolved work or weight
width above 0.02. The two experiments share the work
rule and calibration. Agreement cannot by itself
establish an absolute mass unit.

## 2b · Emergent consensus universe

The two ends can compare a landing, their currents
and their marked intervals. They have no demonstrated
alignment of transverse spatial frames. In particular
the generator uses **local port labels** in the
carried basis. The sign of a closed analyzer path
therefore tests transport through this instrument.
A spatial spin measurement requires a relation to
independent spatial rotations. The table replay also
keeps a classical explanation of these observations
open. Neither construction coherently recombines
two different assignments of identical charges.
There is no measurement of exchange statistics.
