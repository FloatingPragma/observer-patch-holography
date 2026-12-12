# Can one observer measure Λ from a passing pulse?

**Four directions and one clock can suffice.** A passing flash triggers
successive markers. Each marker sends its own signal to one freely
falling listener. On the constant-curvature vacuum branch the directions
and arrival times give Λ without a remote clock, a distance survey or a
horizon assignment. A fifth signal tests the inferred rate.

On the Level 202 aperture the first four bearings can be reproduced at
a positive rate. They predict **−59.945°** for the fifth. The listener
reports **−74.008°**. The disagreement survives rounding. A second
ending repeats a direction exactly where the hypothesis forbids that
even with a nonuniform clock. The positive rate from four signals fails
as a measurement of Λ.

[Exact inputs and bounds](record.json) · [Reader](read.py) ·
[Lean identities](Track.lean) · [Flat and curved controls](test_track.py)
· [A test using only event order](../aperture_distance/incidence/README.md)

## How a single clock would suffice

Use direct null propagation in a regular patch of four-dimensional
constant curvature H² = Λ/3 ≥ 0, with the vacuum stress reference
identified. Measure proper time τ in light-distance units. The listener
must be geodesic, with parallel transported axes. The markers can move.
Require each to respond at its passage by the very same off-axis null
ray. Direct links from every earlier event to every later event on the
track qualify this collinearity in one conformal Minkowski chart. Indeed
a broken sequence of future light segments has lightlike total displacement
only when equality holds in the spatial triangle inequality.

For positive H use the contracting flat chart around the listener,

    ds² = (−dη² + d𝐱²)/(Hη)²,     𝐱_listener = 0,    η = exp(Hτ)/H.

Use a patch containing the relevant events with η positive. The
coordinate spatial axes rescaled by Hη are parallel along the listener
(the time derivative of the rescaling cancels the connection). This
choice of chart says nothing about the sign of the expansion of a
population. In flat space take η = τ.

Rotate spatial coordinates within this calculation so the passing
pulse has x = η_emit − λ and fixed transverse offset b > 0. Let
r² = x²+b². When the secondary signal arrives, η = η_emit+r. Its
bearing θ, measured from the positive x direction, satisfies

    cot(θ/2) = (r+x)/b = (η−λ)/b.

Thus the direction turns strictly monotonically along a great circle.
No proper-time calibration enters that order test. The first equality
uses the direction toward the marker. Turning all bearings into the
opposite propagation directions leaves their separations unchanged.

For any four ordered receipts put dᵢⱼ = sin(openingᵢⱼ/2). Each
dᵢⱼ is the difference of the two cotangents in absolute value times
sin(θᵢ/2) sin(θⱼ/2). Endpoint factors, offset and impact cancel,

    X = d₁₂ d₃₄/(d₁₃ d₂₄)
      = (η₂−η₁)(η₄−η₃) / [(η₃−η₁)(η₄−η₂)].

Select proper-time gaps 2D, D, D, D with D > 0. Then the positive
branch has conformal arrivals proportional to 1,q²,q³,q⁴,q⁵ with
q = exp(HD). Write Y for the same ratio on receipts 2 to 5. Hence

    X = q/(q²+q+1),      Y = q/(q+1)² = X/(1+X) ≤ 1/4,
    Λ = 3 acosh²((1/X−1)/2) / D².

For flat geometry the linear times give X = 1/3, Y = 1/4 directly.
The positive branch has a unique q ≥ 1 given compatible X.
[Track.lean](Track.lean) checks the scalar reduction, uniqueness
and forecast. In the [controls](test_track.py) the decoder uses
actual directions generated from events, recovering the flat limit
and q = 2 with Y = 2/9. For D in seconds divide Λ by c².
A qualified measurement inconsistent with 12π divided by the proposed
horizon area would falsify that assignment on this branch.

## One track and two possible endings

Use the [same six-side reader](../aperture_distance/README.md)
at loop 2, including observer 0. The release, two manifest digests,
port digest, oriented sides and all signed first responses are in the
[receipt](record.json). These are follow-up simulations of the c3
comparison on surveyed wiring. Each independent arm launches one
unit electric circulation with zero magnetic difference on matched
copies. Reverse the circulation as a control. Compare with parking.
The programme specifies offsets from the initial launch for making
copies and lining up differences. It gives no elapsed proper time.

| Marker | Trigger offset | First change at loop 2 after marker launch | Local report | Bearing |
|---|---:|---:|---:|---:|
| 45 | 0 | 2 | 2 | 12.731° |
| 26 | 3 | 3 | 6 | −33.004° |
| 56 | 4 | 4 | 8 | −46.102° |
| 107 | 5 | 5 | 10 | −54.559° |
| 149 | 6 | 6 | 12 | −74.008° |
| 147, alternate ending | 6 | 6 | 12 | −46.102° |

Each track has 36 distinct holders including the listener. The two
alternate markers overlap one another and are used on separate copies.
All ten ordered earlier-to-later transfers **within each track** have
first lag equal to the offset difference, including the direct first
to last. The replay checks that every active edge before each step
has both incident columns surveyed. The two signs give opposite
responses. The first-arrival comparison is therefore protected from
the unobserved exterior for these arms.

The example was selected retrospectively among ordered first-contact
chains. The fifth direction is withheld from the four-input calculation.
This is an algebraic consistency test, with no statistical claim about
a fresh sample. For equal proper durations per local report, the first
four give X = 0.311984 and an **apparent** H of 0.224651 per report.
The code builds a forward example at that value. In units with first
conformal reception 1, the impact is 0.767031, the offset 0.118705,
and all emission times are positive. The example predicts Y = 0.237796.
The measured directions instead give Y = 0.427257.

For absolute error at most 10⁻¹⁰ per signed side difference the doubled
moment moves by at most twelve times this error. The shortest doubled
moment exceeds 2.82 × 10⁻⁷. The replay bounds each unit-vector chord
error by 0.0044, and by 0.00011 for the first four. Each dᵢⱼ changes
by at most the larger of the two chord errors. Rational square-root
bounds give X in [0.31117, 0.31280], predicted Y in [0.23732, 0.23827]
and observed Y in [0.38387, 0.47494]. This precision applies to
simulated means. It is an instrument requirement for a physical trial.

On the alternative arm the last moment is **exactly 1/81** of the
third. Their equality in direction at two distinct reports contradicts
strict monotonicity in the exact means. That equality alone has no
positive error margin. The two endings also give different directions
at the *same* report, with half-chord above 0.241. If the common first
events and the receiver history are identified across copies, a single
null line through them can intersect that last past light cone only
once off axis. This second check tolerates the stated error without
a uniform clock.

The [observer geometry paper](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L885-L895)
and [celestial comparison theorem](../../../../../../Lean/Geometry/CelestialSoldering.lean)
separate frame agreement from establishing a null displacement.
These results exclude the tested joint identification of first changes,
nonrotating bearings and free observer history. They leave other
operational reconstructions open. The [static route](../static_cap/README.md)
does not require any of these signal identifications.

## Replay

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/passing
m=model.candidate_laws.reciprocal_seam.openwave.row_28.passing
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Track.lean")
~~~

To rebuild from the mounted surveys pass the release observations
directory to the reader with `--mounted`.
