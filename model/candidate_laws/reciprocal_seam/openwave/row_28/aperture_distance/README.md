# Four flashes and one optical distance determine Λ

[Two shared signals](shared/README.md) give identical readings at both groups on eight launches outside the calibration set. By report six either group can separate four arbitrary linear amplitudes from this pair of histories. A two-sample direction rule fails the circle test.

[An extra listener](incidence/README.md) tests the event assignment before measuring any angles. It receives a reply three reports early. [One carried clock](ruler/README.md) can replace the ruler under a specified motion protocol. A [phase comparison](bands/README.md) recovers three consecutive samples on each of eight links but fails on the fourth. [One passing pulse](../passing/README.md) gives a separate measurement with one free listener.

**The clock at the centre need not fall freely. The relays can move
sideways and accelerate.** On the four-dimensional de Sitter branch,
four light paths from the same emission to the same final reception,
each relayed once, determine a dimensionless curvature factor. Just
one calibrated angular diameter distance sets its scale. A fifth path
tests the reconstruction. This avoids an identification of the
screen with a horizon.

In exact controls the same reader gives Λ = 3/25 for vacuum radius
5 and zero for a flat region, including after changing the observers'
velocities. On Level 202 two groups each decode all 81 simultaneous
four-mark words. Their first electric readings fail a **necessary
angle test** even allowing two degrees per direction. The failure
occurs before using frequencies or a ruler. It applies to this
detector and identification of events.

[Angle and frequency calculation](control.py) · [Controls](control.json)
· [Scalar chord proof](Chord.lean) · [Distance and clock identities](Distance.lean)
· [Two receivers](flashes.json) · [Code](flashes.py) · [Shorter test](short.json)
· [Replay](short.py) · [Checks](test_distance.py)

## What the observers have to measure

Let a tip observer send four distinguishable light pulses at event P.
At each Bᵢ a relay receives and immediately sends a pulse. The four
replies reach one observer at **one event** Q. The observers at P and
Q may be different. Each observer compares only its local rays, angles
and calibrated frequencies. Use angular separation between propagation
directions. The deflection at a turnaround is π for exact reversal.
The marks identify adjacent ends of each leg. An outgoing carrier
need not equal the incoming carrier at a relay.

* At P and Q record the six pairwise openings at each tip. Call the
  squared sines of their half angles aᵢⱼ and bᵢⱼ.
* At Bᵢ measure the deflection θᵢ. For each leg use the **relay's**
  frequency divided by the corresponding tip's frequency, measured
  along that same leg. Multiply the two ratios and sin²(θᵢ/2) to get
  Sᵢ. The second ratio therefore uses emission over reception.
  Local frequency units must be calibrated against one another.
* At Q survey a calibrated transverse area at B₁ in an infinitesimal
  light bundle and measure its solid angle. The square root of area
  divided by solid angle is the single length L_Q₁. A finite aperture
  needs a bound on its difference from the infinitesimal reading.

Require direct null legs in a common regular region without caustics,
unique relays, geometrical optics and constant sectional curvature
k = Λ/3 ≥ 0 in light-distance units. For the inference of the vacuum
term require the same vacuum stress reference. Einstein vacuum alone
allows Weyl curvature. [One way to establish constant curvature](../central_ball/README.md)
uses an independently verified smooth spherical vacuum with a regular
centre. No step here uses a universal time or a simultaneous spatial
slice.

## Why the comparison works

For k > 0 represent that effective geometry by X·X = 1/k with one
negative sign. Each direct null leg is an affine straight line in
these coordinates. Use the endpoint difference as tangent, so the
affine interval is one. Its contraction with the local unit clock
velocity, with sign reversed, is L at that end. It equals angular
diameter distance from that end along the ray. Indeed the transverse
Jacobi equation has zero tidal matrix in constant curvature, since
the tangent is null and orthogonal to the screen. An initial unit
angular change gives transverse speed L, hence transverse separation
L at parameter one. Projection between the two transverse screens
preserves this area modulo the ray. The ratio of the two L values
on the same leg is its frequency ratio. For k = 0 use ordinary
Minkowski coordinates. The coordinates are just a means of deriving
relations among the readings.

Set T = −(Q−P)² > 0, sᵢⱼ = (Bᵢ−Bⱼ)² and write L_Pᵢ and L_Qᵢ for
the two tip distances. Adding the two future null vectors at a
relay and subtracting the rays at each tip gives

    T = 4 Sᵢ L_Pᵢ L_Qᵢ,
    sᵢⱼ = 4 aᵢⱼ L_Pᵢ L_Pⱼ = 4 bᵢⱼ L_Qᵢ L_Qⱼ.

Thus Dᵢⱼ = sᵢⱼ/T = √(aᵢⱼ bᵢⱼ/(Sᵢ Sⱼ)). Use zeros on the diagonal.
For three distinct rays at both tips,

    L_P₁/L_Q₁ = √(b₁₂ b₁₃ a₂₃ / (a₁₂ a₁₃ b₂₃)).

One length now fixes T. [Lean](Chord.lean) checks the cancellations,
the ratio and the final scale. The geometric premises and the
circumsphere argument are given here.

Transform within the effective description so that the tips are
(±√T/2, 0, √(1/k + T/4)), with the middle entry a spatial three-vector.
Each B is null from both tips. Subtraction sets its first component
to zero. Taking the inner product with either tip fixes the last
component to (1/k)/√(1/k + T/4). The three-vectors lie on a sphere
of squared radius r² = T/(4+kT). In flat geometry r² = T/4.

Four affinely independent relay points therefore suffice. Check that
the Gram matrix (Dᵢ₄+Dⱼ₄−Dᵢⱼ)/2 for i,j ≤ 3 is positive definite.
Let λ be the barycentric weights of the centre. Since the weighted
sum of centred vectors vanishes, Dλ is the constant vector 2r²/T.
The matrix is invertible. A kernel vector must sum to zero by pairing
it with λ, and then its quadratic form is minus twice the squared
norm of its weighted vector sum divided by T. Affine independence
forces that kernel vector to vanish. Consequently

    w = D⁻¹ 1,    λ = w / Σwᵢ,    C = Σwᵢ / 2 = 1+kT/4,
    Λ = 12(C−1)/T.

The reader rejects C below 1 on this branch. A fifth point must satisfy 2C Σ λᵢ Dᵢ₅ = 1. This is a necessary test.
A changed fifth relay fails in the controls. Three points alone admit
spheres of different radii with centres along the normal of their
plane. Without any length, scaling every distance by a factor g
preserves the angular and frequency data and divides Λ by g².

**Two reductions.** If both tip velocities are tangent to their
connecting timelike geodesic, then L_Pᵢ = L_Qᵢ = r. One path gives
Sᵢ = C, including for transverse relay motion. This is the angle
correction to the [radial frequency comparison](../reciprocal_frequency/README.md).
It requires the instantaneous carrier ratios on the rays. A later
sampling window alone does not suffice.

Alternatively measure four L_Qᵢ with affinely independent sky directions
nᵢ. The tangent projection of the past tip difference P−Q at Q has
squared norm −T−kT²/4. Dotting with Bᵢ−Q gives −T/2. In the local
frame this says 1/L_Qᵢ = A + b·nᵢ with A²−|b|² = k+4/T. One relay
measuring the angular distances to both tips and its deflection gives
T = 2 D₁D₂(1−cos θ). The outgoing distance needs Q to report the
illuminated area for the aperture subtended at the relay. [Lean](Distance.lean) also checks a failure
control. If both relay distances equal L_Qᵢ for each ray of a
positively balanced sky, then k = 0. Treating all three distances
as interchangeable can erase the effect.

## A test before trying to measure a ruler

Four marked emissions received together at two different events must
give the same quantity at both receivers,

    X = sin(α₁₂/2) sin(α₃₄/2) / [sin(α₁₃/2) sin(α₂₄/2)].

The squared version follows by cancelling the four distances in
the chord equations. This test needs no common earlier tip. It holds
even in one conformally Minkowskian chart with direct null legs, by
using the flat chart chords and the conformal invariance of local
angles. Each receiver may be moving independently. The test excludes
neither lensing outside this domain nor a different assignment of
events or directions.

Use the [Level 202 port survey](../light_area/collective/README.md)
and the [six-side direction reader](../sky_angles/README.md). The
groups are loops 2 (including observer 0) and 18. Launch on loops
116, 133, 135 and 139. All 36 holders are distinct. Each source
circulates one unit in either orientation or stays parked. These are
commissioned initial electric differences on matched copies with zero
magnetic difference. Use the free c3 comparison programme. The
[receipt](flashes.json) pins both archived manifests, the port digest,
the oriented sides and all calibration readings. The cases are
retrospective selections for separation from the studied aperture.

The ports are quiet through three comparisons and first respond on
the fourth. Every earlier active edge has both incident columns
surveyed, so the exterior cannot change this prefix. Each group sums
its signed changes times the six corresponding unit directions at
60° intervals and takes the bearing of that vector. The four
calibrations use separate copies. For concurrent releases each
six-vector is the sum of the four calibrated columns with signs.
Both maps have rank three over the reals, but all 81 ternary words
are distinct **at either listener**. The smallest maximum side
difference is 5/314928 and 1/209952 respectively. A direct simultaneous
trial, reversal, a second word and parking confirm the linear decoder.
Arbitrary real amplitudes are not recoverable at either listener alone.

| Listener | Calibrated bearings in source order | X | Enclosure with up to 2° per direction |
|---|---|---:|---:|
| 2 | 180°, 12.73°, 33.99°, 60° | 0.58329 | 0.42162 to 0.79354 |
| 18 | −60°, 0°, 37.93°, 62.83° | 0.27414 | 0.19124 to 0.38328 |

The reader bounds each unit vector displacement by 0.035, covering
2°. Each half-angle sine is half a unit-vector chord and changes by
at most 0.035. Rational root bounds give the disjoint intervals.
Separately, error at most 1/40,000,000 per signed mean suffices for
that displacement bound in the tested direction rule. The doubled
moment moves by at most twelve times that error. These are alternative
error budgets, with no allowance for an additional uncalibrated gain.
Weighting each side by its adjacent exterior face area cancels its
last inverse-area factor. This also fails, giving 0.66984 and 0.42105.
The signal changes are simulated means. They are not archived single
shots.

**A smaller failure and a useful later reading.** Launch one unit
on loop 36 or three on 39. At comparison two loop 2 has exactly
the same six readings. Loop 17 sees (1,1,1,0,0,0)/135 or
(1,1,1,0,0,10)/135, separating the proposed directions by 109.1°.
A zero angular chord at one observer requires a zero chord at
the other under the same direct-ray hypotheses. At comparison
three loop 2 can distinguish the preparations. Its sums are 269/4050
and 103/1350. The [short record](short.json) shows why reading
only the first increments can lose information.

These failures concern a particular identification of a group of
six reports with one local sky and of equal count labels with a
common arrival. They leave open a sky reconstructed from further
measurements. The model has yet to establish qualified rays and events,
frequency standards and one transverse length on the same observers.
Consequently the controls demonstrate an inference, without supplying
a measured cosmological constant for the [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion).
For the [fixed-area prediction](../static_cap/README.md), a qualified
result inconsistent with 12π divided by the proposed area would be a
falsifier.

## Replay from the repository root

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/aperture_distance
m=model.candidate_laws.reciprocal_seam.openwave.row_28.aperture_distance
python3 -B -m "$m.control" | diff - "$d/control.json"
python3 -B -m "$m.flashes" | diff - "$d/flashes.json"
python3 -B -m "$m.short" | diff - "$d/short.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Chord.lean" && lake env lean -j1 -DwarningAsError=true "../$d/Distance.lean")
~~~

For both mounted surveys pass the release observations directory with
`--mounted` to the flashes command.
