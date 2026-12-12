# Two laps, one clock and a gyroscope

**A traveller can infer Λ from two trips around the same circle at
different speeds.** The traveller records elapsed proper time and the
total turn of a freely carried direction relative to the outward normal.
This needs neither a clock at the centre nor a measurement of the
circle's size. A third speed checks the prediction. The implication
is for a uniform circular route in the regular static de Sitter vacuum.

A Level 202 transfer around loop 15 carries a two-colour marker back
unchanged. Whole turns could be hidden. Even allowing those turns, the
marker cannot be this gyroscope for every uniform slowing of the route
under the proposed timing rule. The law does not promise that the
bookings carry a torque-free spatial direction or trace such a circle.

[Transfer and inference](read.py) · [Receipt](record.json) ·
[Scalar proof](Gyro.lean) · [Checks](test_gyro.py) · [Area criterion](../static_cap/README.md)

## What all the surface measurements could miss

Grant an absolute proper area calibration, even one accurate to every
decimal. On a round, supported surface of fixed positive radius r inside
a static de Sitter patch put k = Λ/3, q² = 1−kr² > 0. In light-distance
units the induced spacetime metric is

    −q² dt² + r² dΩ² = −dτ² + r² dΩ²,       τ = q t.

Compare any two curvatures with 0 ≤ k < 1/r². The stationary clocks'
proper times and all intrinsic distances agree under this identification.
A protocol using only this induced geometry and the same local instruments
therefore cannot distinguish the two. This includes adaptive choices.
At each matched past record the same prescription selects the next
preparation and its conditional outcome probabilities agree. Induction
gives equality of every finite record distribution. For example, the
[49 paths on the two loops](../action_area/turn/README.md) have the same
action readings at the same intrinsic lengths, times, coefficients and
boundary conditions if assigned to this kind of layer.

This comparison concerns the embedding of a supported interior surface.
It does not place a stationary clock on the null horizon. Couplings
to support, a normal derivative, a field determined by a bulk vacuum
or a direct ray leaving the layer can distinguish the embeddings.
One route to the [area formula](../static_cap/README.md) needs just
such a distinction. Even when the traveller never leaves the surface,
a gyroscope can compare to parallel transport in the ambient vacuum.

## What the traveller measures

Choose one fixed great circle of the stationary sphere. Complete one
lap at each of two distinct constant local speeds, with the same
orientation and a marked starting station. Each lap begins and ends
while moving at that speed. Use a torque-free gyroscope and count
signed rotations continuously against the local normal in the plane
of motion. Retain whole turns. The clock travels with it. Let T be
the elapsed proper time multiplied by c and w the number of turns,
with sign chosen positive for the given direction. Assume an effective
four-dimensional vacuum with the [common stress reference](../volume_readout/VACUUM.md).
The circle, spin transport, uniform motion and proper clock are all
physical qualifications.

Use the static line element with radial term dr²/q², and the orthonormal
static time, radial and azimuthal directions e₀, N, eφ at the equator.
Write v for speed in light units, γ² = 1/(1−v²). The velocity and
its comoving forward direction are U = γ(e₀+v eφ), E = γ(v e₀+eφ).
The static connection gives

    ∇_U N = γ(q′ e₀ + v q eφ/r),
    E · ∇_U N = γ² v (q/r−q′) = γ² v/(rq).

Indeed q′=−kr/q. The direction perpendicular to the equatorial plane
is parallel along the route. Fermi–Walker transport of a gyroscope
has zero change after projection into the instantaneous rest space.
Thus the second expression gives the rotation rate of the reference
plane axes against that gyroscope, including the motion of the normal
itself. Even flat spacetime gives a full turn times γ.

Integrating over T = 2πr/(γv) gives w = γ/q. In particular

    w² = a + b/T²,       a = 1/q²,       b = (2πr)²/q²,
    Λ = 12π² (a−1)/b,    shell area = b/(πa).

Two distinct durations fix the line. Require a ≥ 1, b > 0. One lap
alone generally leaves an interval of choices. If the clock's gain
is unknown, a remains determined, as does the ratio 1−1/a of the
shell area to the horizon area. A separate proper
area calibration would then suffice. With an independent calibrated
clock one obtains Λ directly. To compare the proposed horizon area A
in the same length units, test **π A (a−1) = b**. This test can fail.

For a control take circumference 3, q = 4/5 and speeds 3/5 and 5/13.
The readings are (T,w) = (4,25/16), (36/5,65/48). They recover
a = 25/16, b = 225/16 and Λ/(12π²) = 1/25. They predict 17/12 turns
at duration 45/8, as given independently by speed 8/17. A flat
control at the same circumference gives a = 1. Tests also use q = 3/5.
These are geometric controls. A spherical mass, a different path or
a torque acting on the marker requires its own treatment.

With uncertainties first bound x = 1/T² and y = w² for each lap.
For the fast and slow laps take the interval differences in x and y.
If both are strictly positive their quotient Δy/Δx encloses b.
Use y−bx to enclose a, then intersect with a ≥ 1 and propagate the
intervals into Λ. If zero slope is allowed the inverse can be
unbounded. An unresolved whole turn requires a union over the possible
counts. Testing the stationary value a = 1 calls for enough precision
to resolve the predicted excess kr²/(1−kr²).

## Which orientation can return on the Level 202 law?

Use the [two-cut survey](../action_area/turn/README.md) of release
20261203-electric-seams-v1 around observer 0 (1597151118). The receipt
includes both manifest digests and the survey hash. Home 1597150344
sends a stock once around loop 15 by six [full exchanges](../../../electric.py#L55-L58)
with vacancies, leaving three balancing stocks at rest. Repeat in the
opposite direction. These follow-ups use the verified enrolments.
No travelling gyroscope was recorded in the archive.

The sender retains a reference for two equal-charge colours 1 and 2.
Each basis launch returns the same label to the sender. Both have
amplitude one on every exchange, no collar, the same initial field and
the same ordered changes of outward flux, −1 on each leg. Consequently
every coherent superposition on this pair returns with the same relative
amplitudes. Inserting any number of the registered free field steps
between moves leaves the conclusion intact. At each move both branches
act on the field identically, and at each wait they undergo the same
field evolution. This is an induction on the actual operations, with no
assumption that the field itself returns. Exclude other bookings or
interactions with the transported colour.

For a real pair of amplitudes (x,y) read the probabilities on colour
1 and on the positive diagonal superposition on separate copies at
home. These are supplied calibrated projections in the retained frame.
The two contrasts, twice each probability minus one, are the cosine
and sine of the marker angle. The two initial inputs (1,0) and (1,1)
give respectively (1,1/2) and (1/2,1) as probability pairs, unchanged
on return. A signed quarter-turn control on the first input gives
(1/2,1) and (1/2,0). The reader detects both changes. It cannot count
whole revolutions.

## Can missed turns save this marker?

Test the joint proposal that the measured angle is the spatial
gyroscope angle modulo one turn, the path is the stated circle, and
repeating each leg with n times the allotted comparison duration
gives uniform motion with carried proper lap duration nT₁. Supply a
continuing program for every tested n. No dispatch label is used as
a measured duration. This is a hypothesis about what a calibrated
travelling clock would have to report.

Measure time in units of T₁. Each wₙ must be a positive integer, with
wₙ² = a+b/n². The first two records could hide 3 and 2 turns, or
4 and 3 turns. The inferred Λ/(12π²) would be 1/5 or 17/28 in these
units. At n = 3 they imply 83/27 and 208/27 squared turns. The
marker returns unchanged again. Neither count works.

There is a finite distinguishing test for **any** proposed pair of
whole counts. Put j = floor(√a). Take an integer n > 2 with
n² > b/((j+1)²−a). The predicted squared count lies strictly between
j² and (j+1)². The program above gives the same marker at this n.
The script constructs this test for the two examples and checks it
for every pair with faster count greater and slower count through 40 and a ≥ 1.

A bound w₁ ≤ M even permits a common test for all such counts. Choose
n² > 4M²/3. Then 0 < wₙ²−w₂ₙ² = 3b/(4n²) < 1. Two integer squares
cannot do this. Lean checks the scalar bound and the inversion from
the two measurements. There is no finite upper count inferred from
the unchanged marker. The argument concerns exact means across the
continuing family. A finite experiment with noise needs a resolution
bound and its own range of waits.

The exclusion is specific to this marker and timing assignment.
The missing physical comparison is a qualified normal or equivalent
extrinsic reading, for example the actual rotation on two timed laps.
The native measurements above establish coherent colour transport
under the specified program. They do not discharge that premise.

## Replay

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.gyro
d=model/candidate_laws/reciprocal_seam/openwave/row_28/gyro
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Gyro.lean")
~~~

Run from the repository root. The first command accepts `--mounted`
with the observations directory to repeat both release surveys.
