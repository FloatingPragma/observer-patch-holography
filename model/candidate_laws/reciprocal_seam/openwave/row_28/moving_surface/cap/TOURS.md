# Can moving observer 0 away from the centre reconcile the clocks and tours?

**No, for a stationary receiver anywhere in a static de Sitter patch under
the direct-ray interpretation.** An earlier [central-shell test](../../waist_test/README.md#can-the-three-nearest-reflectors-survey-a-stationary-shell)
assumed a common lapse on one shell. Here the three beacons may be at
different latitudes and have different clock rates. The receiver can be
supported against gravity. The test uses no angle readings, absolute
lengths, horizon area or preferred choice of centre.

[Readings](tours.json) · [Replay](tours.py) · [Scalar inequalities in Lean](Tours.lean) · [Displaced controls](test_tours.py)

## One return to each beacon, then a tour through each pair

Use the shortest [Level 202 timing panel](../../waist_test/shell-lapse.json)
and the [three beacon hands](../../beacon_observation/results.json) of
release `20261203-electric-seams-v1`. The replay checks the common
receiver 1597151118, journal digest, three reflector identities, two tour
orders, calibrated detector counts and [mounted comparison](../../thermal_scale/README.md#frozen-data-and-current-release).
The frozen and mounted material digests differ as documented there.

Grant stationary locations and propagation throughout both panels,
reciprocal direct null paths, prompt replies and equal proper frequency
of the four one-pulse hands. Each direct reply returns to observer 0 at
the same second appointment. Thus the central proper time for a round trip
is the same T for each. This uses equal endpoints on one receiver's clock.
It gives equal **optical ranges from that receiver**. It need not imply
equal positions relative to a static centre. Let d = T/2 in light units.

For each pair i,j, the tour through i then j takes time Lᵢⱼ. Form
tᵢⱼ = (Lᵢⱼ−T)/T and t = min tᵢⱼ. Both orders return at appointment
four for each pair. The [joint timing replay](../../waist_test/heldout_geometry.py)
bounds t below by 0.918527642, including the shared middle timestamp.
Only three timestamps on a central clock enter this ratio.

Across the same first and last transmitted marks, take the phase advance
at observer 0 **divided by** the advance at the emitting station.
With stationary paths this gives Fᵢ = N₀/Nᵢ for the static lapses N.
The sign of the frequency shift matters. Reciprocal ratios would test a
different statistic. The receiver uses events 10 and 62, each emitter
uses 9 and 61. Write m for the mean of the three Fᵢ. Applying the
[phase bounds](README.md#measured-ratio-and-hypothetical-placements) to
all four hands gives m < 1.000842. The receiver angles use π/4 as
reference to keep the same rational enclosure. The timing and beacon
panels give at least 98% simultaneous sampling coverage by a union bound,
conditional on the detector models and unwrap branches. Calibration,
physical interpretation and systematics lie outside this allowance.

## Which way did the messages actually travel?

**Every earliest tour went through observer 0 twice.** In the [replay](relay.py)
of the published [passive tag protocol](../../clocked_waist_ambiguity.py)
only a productive comparison can forward the tag. Call observer 0 O and the
three beacons A, B, C in increasing address order (1597151106, 1597151113,
1597151119). An ordinary trip via A then B reads O₀ → A₁ → O₂ → B₃ → O₄.
Subscripts identify local records. Every ordered pair gives this pattern.
The peers have no direct connection and O is their only common enrolled
neighbour. The two transfers on the middle leg are forced. Thus the
four-appointment tour concatenates two trips back to O. It supplies no
independent transverse range.

Now change **only the instrument**. Keep every repair and every available
receipt. During the middle leg alone, prevent O from forwarding the added
tag. The two direct legs may use O as before. Read the first return to O.

| First then second | Ordinary return | Return with forwarding withheld |
|---|---:|---:|
| A → B, B → A | 4 | 6 |
| B → C | 4 | 6 |
| A → C | 4 | 10 |
| C → A, C → B | 4 | No return in the recorded domain |

Starting at C, the tag can leave for O or 1597151117. In this record the
latter can pass it only to C or its own next comparison. With O excluded
from forwarding, neither other beacon can receive it. This is a finite
statement through the causal past of O's record 16. It says nothing
about delivery outside that past. A → C can get through B. These
new routes also fail as direct light paths. Their middle leg alone
can exceed the length of a journey via O. The withheld tag never
changes which comparisons a repair makes.

The [receipt](relay.json) records both trials and the 454 nonempty lists
of successors reachable from the launch. A row gives the local version,
the source and all recipients at the next version. The mounted replay
checked the current material hashes, all 344 central receipts, 1,951
events in the past and the original tag transcript digest. Only this
simulated follow-up attaches and suppresses tags. The [portable check](test_relay.py)
also propagates all tagged alternatives one version at a time and tests
an added common peer as a positive control. From RER with the mounted
release, regenerate the receipt with

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/moving_surface/cap
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface.cap.relay "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r3000" | diff - "$d/relay.json"
~~~

## The receiver need not be geodesic

Let R = √(3/Λ) and x = d/(N₀R). In the static coordinates of the
de Sitter comparison put r/R = tanh ρ. Dividing the spatial metric by
the squared lapse N² = sech²ρ gives the optical metric
R²(dρ² + sinh²ρ dΩ²). Direct light times in static coordinates equal
its distances. Receiver times are N₀ times those times.

In the unit hyperboloid representation a point has time coordinate
cosh ρ = 1/N. Let P represent observer 0. Each beacon is represented by
C P + S uᵢ, with C = cosh x, S = sinh x, and uᵢ a unit initial direction
in the receiver's optical tangent space. Projecting onto the time axis
and dividing by the time coordinate of P gives

    Fᵢ = C + S v·uᵢ,       |v|² = 1 − N₀² ≤ 1.

Indeed a boost by ρ₀ along one axis gives time component
cosh(ρ₀) C + sinh(ρ₀) S cos θᵢ, with θᵢ relative to the axis.
Thus v is along that axis with length tanh ρ₀. Denote the mean of the
three uᵢ by w. Cauchy–Schwarz gives (C−m)² ≤ S² |w|².

Taking the Lorentz product of two beacon positions gives
cosh(2x tᵢⱼ) = C²−S² uᵢ·uⱼ. Average over the three pairs to get

    mean sinh²(x tᵢⱼ) = ¾ S² (1−|w|²)
                       ≤ ¾ [2m(C−1) − (m−1)²]
                       ≤ 3m sinh²(x/2).

For t ≥ 1/2, convexity gives sinh(xt) ≥ 2t sinh(x/2).
Thus **4t² ≤ 3m** for every finite positive radius. Lean checks
the mean, projection, bound and contradiction given the stated
geometric, angular and convexity inputs.

The tours require **m > 1.124924**. The clock records bound
the shortest allowed ratio by **0.866390**, more than 0.05213 below
the observed lower limit. Keeping the clocks and the radial time fixed,
at least one transverse time must be shorter by over 5.67% of the
measured lower limit. The ideal appointment counts give t = m = 1 and
also fail. These are the same records as before. The gain is removal
of the centred observer and common beacon lapse assumptions.

## Can the comparison return a positive curvature?

For a proposed x construct Gᵢⱼ = 1 − 2 sinh²(x tᵢⱼ)/S² and
bᵢ = (Fᵢ−C)/S. If G is positive definite, the three directions span
the tangent space. Then |v|² = bᵀG⁻¹b and

    Λ d² = 3 x² (1 − bᵀG⁻¹b).

A physical reading requires an independently determined x or enough
extra observations to determine it, a calibrated time scale and the
geometry above. The [controls](test_tours.py) construct unequal lapse
ratios by boosting the receiver and recover this factor without supplying
the position to the inversion. The observed panels fail for **every** x.
Tagged service can relay a message back through the receiver on its
way to the next station. A tour can then have a long middle leg without
a long optical separation. The result excludes identifying the registered
service with these direct rays. It does not exclude de Sitter expansion
or establish a discrepancy with ΛCDM.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/moving_surface/cap
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface.cap.tours | diff - "$d/tours.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Tours.lean")
~~~
