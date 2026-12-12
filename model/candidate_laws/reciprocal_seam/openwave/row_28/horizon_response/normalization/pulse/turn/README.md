# Five turns fix a radius in horizon units

[Two successive turns](TWICE.md) can replace stationarity with a condition on the comparison order. The [twelve-bearing survey](../area/bearings/README.md) uses the stationary construction below.

**A pair can return to balance and remember which way it went.** Observer
0 compares a home sign with a partner's sign after a triangular route.
A half exchange gives −9/41. Going round the other way gives +9/41.
The home signs alone have zero mean both times.

Five such comparisons suffice to recover the fraction of the horizon
radius at each mark in a regular centred static vacuum description.
The implication uses only interior marks. It requires the identified
tracks to be optical geodesics and the returned angle to be parallel
transport in that same geometry. It requires no clock, supplied physical
angle, equal distances or arrival at an outer edge.

**An independent test fails for the proposed clock.** With the two
catalogue settings the proof predicts a ratio near 81 for prompt radial
echo times. The elapsed relay counts give 388/388. The whole relay
interval cannot serve as that light time on a common calibration.
Both the physical interpretation and the dimensional scale are open.

[Exchange replay](read.py) · [Sign comparisons](record.json) ·
[Timing test](echo.py) · [Ratios](echo.json) · [Controls](test_turn.py)
· [Scalar proof](Turn.lean) · [Chronological relay](../returns/README.md)

## What the observers compare

Use the [balanced opening](../../../../record_ball/recovery/README.md)
on the home pair 1597151118 and 1597151106 with probe 1597150785.
The [pulse receipt](../record.json) and both manifests of release
`20261203-electric-seams-v1` are checked again. The radius 3000 run
has SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The path and initial data come from the surveys. The pulses, comparisons
and returns are simulated follow-ups to event 30004791520251. Supply
matched pure copies, parking, basis selection, disclosure, fresh probe
colours and booked exposures. Neither measured setting is amplified.

Let g be the two by two coefficient table of an unnormalized pair.
Its home table is gg†. Align the partner once to put the opening at
I/√2. Read each partner axis in its transposed basis so the three
initial correlations are +1. Compare joint signs on repeated trials.
An intervening partner rotation can leave every home sign unchanged.
The terminal cross comparison detects it.

* On one leg, select the unchanged probe colour on two visits with
  exposures h and 2π−h in the same basis. Count losses at both.
  Restore that basis. The two factors on the affected component are
  conjugates. The net right factor on g is positive with eigenvalues
  1 and cos²(h/2). The lost home table has rank one.
* For a normalized target table Y choose the axes of
  g⁻¹ Y (g⁻¹)† and divide it by its larger eigenvalue. The positive
  square root is exactly the right factor just described, with h
  chosen by the smaller eigenvalue. This is the unique positive
  right factor reaching Y with maximal retention. A free final
  unitary is detectable on the joint readings up to overall phase.
* For mark n repeat the same radial double visit |n| times, selecting
  opposite X axes for opposite indices. Use n = −2, −1, 1, 2, 3.
  Put a = sin²(h/2)/(2−sin²(h/2)), aₙ = tanh(n atanh a).
  The home X mark is xₙ = 2aₙ/(1+aₙ²). The transverse mark always
  has Y sign 3/5. From each radial mark go to the transverse mark
  and then to balance using the prescription above. Run the reverse
  circuit independently. No setting uses the predicted terminal turn.

Divide g by a square root of its determinant to obtain G. The four
Hermitian tables G(I,X,Y,Z)G† are an orthonormal frame for the
determinant form of signature (+,−,−,−). Its first entry is exactly
the [unit hyperboloid of home signs](../../../../record_ball/OPTICS.md).
Right multiplication by a determinant-one positive factor is a boost
in this moving frame. Indeed, write the factor as exp(s N/2) with N
a unit Pauli direction. The perpendicular entries stay fixed because
they anticommute with N. The entry along N becomes the tangent of the
hyperbolic geodesic, with derivative normal to the hyperboloid. This
is parallel transport for the **record** metric on every leg.

Write b = 1/3 for the transverse half radius. The positive frames
from the origin are proportional to I+aₙX and I+bY. The middle leg
must have positive right factor. Multiplying (I−aₙX)(I+bY) on the
right by D = I+i aₙ b Z gives a Hermitian matrix of positive trace
and positive determinant. Thus the normalized D is precisely the
frame that travels back to balance. Conjugating X gives the
following home correlations against partner X.

    Cxx = (1−aₙ²b²)/(1+aₙ²b²)      Cyx = −2aₙb/(1+aₙ²b²)
    Tₙ = Cyx/(1+Cxx) = tan(θₙ/2) = −aₙ/3

| Setting, n = 1 | Home X at the radial mark | Returned Cyx | Kept pairs for signal equal to one standard error |
|---|---:|---:|---:|
| Near 51 | 1.8816770 × 10⁻⁶ | −6.2722567 × 10⁻⁷ | 2.54 × 10¹² |
| Far 1 | 2.3230573 × 10⁻⁸ | −7.7435244 × 10⁻⁹ | 1.67 × 10¹⁶ |
| Half exchange | 3/5 | −9/41 | 20 |

These are probability calculations. The final column uses independent
sign products with variance 1−Cyx². It gives no precision guarantee for
the five-turn inversion. Retracing a radial path gives the identity,
reversing the triangle reverses Cyx, and adding Z on the returning
partner reverses both Cxx and Cyx without changing any home count.
An exact blank collapses the radial marks.

## A physical interpretation with no outside station

Take a static vacuum centre with lapse squared 1−K|y|², K = Λ/3,
signed areal coordinate y on the chosen axis and optical metric
[as derived for the straight tracks](../../INCIDENCE.md). Allow
either sign of K. Require the same stationary marks across copies,
the listed incidences on geodesic tracks and the signed rotations of
a frame parallel in this optical metric around the identified triangles.
The sign convention may reverse globally.

**One projectivity.** Include the centre as mark zero. For x = x₁
use the two projection centres I and K₀ and the line of W(z) from
[the four-flag construction](../README.md). For z = xₙ, −2 ≤ n ≤ 2,
the ordered triples are I, W(z), z and K₀, W(z), xₙ₊₁, with the
five W marks collinear. Indeed xₙ₊₁ = (z+x)/(1+xz).
[Exact checks](test_turn.py) put every mark inside the ball, including
the two projection centres off both lines. Each triple can be checked
by a common rejection direction on maximal continuations. Requiring
these incidences and nondegeneracies in the physical optical chart
makes the successive radial positions an orbit of **one** projectivity.
No equality between y and a sign has been imposed.

**Rotation.** In the triangle plane set z = y/(1+√(1−K|y|²)) using
complex coordinates. The inverse is y = 2z/(1+K|z|²), and substitution
gives optical metric 4|dz|²/(1−K|z|²)². Radial parallel transport
preserves angles relative to the normalized coordinate axes, since
reflection fixes the radial geodesic and its tangent is parallel.
For real radial zₙ the map (z−zₙ)/(1−K zₙ z) is an isometry by
differentiation. It takes the middle leg to a radial leg. At departure
its derivative is positive, at arrival it has the phase of
(1−K zₙ v exp(iα))⁻² for the common transverse point v exp(iα).
Undo this phase to get the returned frame. Hence

    Tₙ = −K zₙ v sin α / (1−K zₙ v cos α).

A flat chart gives zero, excluded. Put tₙ = 1/aₙ. The five observed
turns imply 1/zₙ = A tₙ+B with A = 3K v sin α and B = K v cos α.
The signed transverse direction absorbs orientation. Neither v nor
α is supplied. In reciprocal areal positions the equations become

    wₙ = 1/yₙ = (A tₙ+B + K/(A tₙ+B))/2.

**Elimination.** The shift in w has form (p w+q)/(w+r), with
p = w₁, −r = w₋₁ since w₀ is infinity. It gives
w₂+w₋₂ = p−r = w₁+w₋₁. The opposite sums in the rotation formula
are B+KB/(B²−A²tₙ²). Since t₁² and t₂² differ, B = 0.
Thus r = p and the next mark obeys

    w₃(w₁+w₂) = w₁(3w₂−w₁).

Set t = t₁ > 1, J = K/A² and mₙ = 2wₙ/A = tₙ+J/tₙ. Substitute
t₂ = (t²+1)/(2t) and t₃ = t(t²+3)/(3t²+1). The difference
between the two sides for m is

    4J(J−1)(t²−1)² / [t²(t²+1)(t²+3)].

[Lean](Turn.lean) checks the scalar elimination after clearing
denominators. Thus J = 1, K = A² > 0. Choosing positive y₁ gives
A > 0. **Every √K yₙ equals xₙ.** Also cos α = 0 and √K v = 1/3.
The fixed points satisfy w² = q = p(2w₂−p) = K. These are horizon
positions if the two fixed outer labels of the extended construction
are included. The radius result itself requires only interior data.

The fifth comparison carries information. At the half exchange take
K = 1, B = 0, A = 3/2. A transverse half radius 1/2 and the first
two opposite pairs fit the four turns on an axis with interior fixed
points. The shift then misses the fifth mark. This control tests the
axis and angle equations only.

## The clock test and the missing scale

Run the conjugate visits on flags 2 and 4 in the
[chronological order 1234](../returns/README.md). After visit 2
the mark is exactly x₁, at count 192. The return retraces to balance. The [independent
comparison](echo.py) checks both pulse settings against those
signs and the elapsed free counts. In a prompt radial echo the central
proper duration τ must satisfy

    c τ √K = 2 atanh x₁ = 4 atanh a.

For the Near and Far commands, respectively, this predicts about
3.76335 × 10⁻⁶ and 4.64611 × 10⁻⁸ for the left side. The names
identify the pulse receivers that set the exposure. The larger
inferred radius belongs to the Near command. With the stated phase
error ±9.001 × 10⁻⁹, rational bounds give **80.994 < τNear/τFar <
81.006**. Both simulated programs return at count 388. A common
conversion and a common additive delay cannot account for this.
With arbitrary nonnegative delays and the same full duration, the
prompt part at Far could occupy at most 1.235% of that duration.
Both trials spend 368 comparisons on messages and 20 on the same
challenges. Even the sums of the four exposures are equal at 4π.
This result excludes a light-time interpretation of that full
interval. It leaves other clocks and the law open.

One calibrated prompt τ at a nonzero mark would give
Λ = 12 atanh²(x₁)/(c τ)². Equivalently one independently measured
proper shell area S at that mark would give Λ = 12π x₁²/S. Scaling
all lengths and times together preserves every angular observation.
The [twenty face labels](../area/README.md) alone supply no proper
area. The [Level 202 value](../../../../static_cap/README.md) therefore
still requires its physical area identification. A failure of the five
rotations on independently identified tracks, or incompatible
calibrated prompt times, would reject this particular reconstruction.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_response/normalization/pulse/turn
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization.pulse.turn
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m "$m.echo" | diff - "$d/echo.json"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Turn.lean")
~~~
