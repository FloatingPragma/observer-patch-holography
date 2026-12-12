# Which station answers first?

**Even the order of the first electric replies fails a test of direct light ranging.**
Five calling stations on the Level 202 survey can split into all 15
possible pairs of nonempty groups according to which of two responders
answers first. Any five stationary locations in the three-dimensional
optical geometry of the static vacuum must miss at least one grouping.
This holds even if each caller uses a different nonlinear conversion
from round-trip range to its clock readings and rounds them into bins.
It only requires that a strictly earlier answer indicates a strictly
nearer station.

[Selection log](DESIGN.md) · [Named endpoints and electric samples](record.json) ·
[Experiment](measure.py) · [Dimension proof](Five.lean) · [Independent recurrence](test_order.py)

## What could settle OW-28?

On the stated vacuum branch, identifying the calibrated Level 202 area
with the same observers' proper horizon area [implies the absolute
Λ](../static_cap/README.md). Range and clock comparisons on an interior
shell offer one way to measure it. The [seven-station test](../clock_ring/README.md)
ruled out a direct conversion of first responses into durations. Here we
ask whether the same detector at least puts stations in the right order.
The comparison uses neither an area calibration nor a vacuum rate.

## A race read by one caller

A station is an enrolled pair of holders. On matched preparations a caller
launches one signed electric change. The respondent compares with a parked
copy. Its first above-threshold difference triggers its own pulse. Subtract
an arm in which this second pulse is withheld. The field step is linear
on these differences and reciprocal. The return leg therefore has the
same trace in reverse service, independent of the incoming wave. Keep the
same trigger on both legs. An answer after t local comparisons thus needs
2t comparisons on the round trip, up to a common instrument delay. Only
the order on the caller's hand is used. There is no common time origin.
The detector, continuing appointments, paired copies and equal waits are
supplied. A physical signal with unequal path or station delays could
behave differently.

The grid shows first one-way crossings at 0.0001 electric thirds for each
calling port and each reply port. A dash means no crossing through four.
Only a response within that window can win. The port indices refer to
the sorted surveyed seams. The [receipt](record.json) gives both owners
and both faces for every port.

| Caller | 66 | 72 | 74 | 79 | 88 | 107 | 140 | 144 | 148 | 172 | 287 | 323 | 426 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A · 81  |3|4|–|2|2|4|3|3|1|3|3|1|3|
| B · 320 |2|2|–|3|2|–|–|–|3|2|4|3|1|
| C · 175 |3|3|2|2|4|3|3|–|3|1|2|–|3|
| D · 179 |3|2|1|1|1|2|2|3|2|2|–|3|3|
| E · 326 |–|3|3|4|4|–|3|4|3|–|4|1|3|

For instance A through D all hear 79 before 140, while E hears 140 first.
In each entry below the named callers prefer the first responder and
every other caller prefers the second. E always belongs to the second
group, so each split is listed only once.

| First group | Responders | First group | Responders | First group | Responders |
|---|---|---|---|---|---|
| A |144, 72| BC |172, 79| ABD |88, 140|
| B |66, 79| ABC |172, 74| CD |74, 323|
| AB |66, 74| D |107, 287| ACD |79, 72|
| C |107, 88| AD |88, 426| BCD |72, 323|
| AC |287, 72| BD |88, 148| ABCD |79, 140|

In all 75 decisions the winning trace passes 0.0001 **before the first
nonzero sample** of the other. All signs survive reversing the charge
pulse, changing the threshold anywhere from 0.0000001 to 0.0001 and
one division of error (0.00000001) on the differenced readings. This is
a calculated response, with no claim about single-shot quantum noise.
At 0.001 the entire panel gives only 12 splits. At the stated range of
thresholds removing any one of the 13 responders leaves at most 14
certified splits. We did not minimize over other panels.

## Why one grouping must be missing

For static de Sitter direct light paths the [optical metric](../lapse_line/README.md)
is hyperbolic. Write a point as the four real coordinates
v = (cosh ρ, sinh ρ n) on the unit hyperboloid, with radial distance
ρ in curvature units and unit direction n. The hyperbolic cosine of
distance from v to a responder w is v₀w₀ − v₁w₁ − v₂w₂ − v₃w₃.
Subtract the two cosines in a race. Its sign is a **linear function of
v**. Local constant clock factors drop out. The same argument holds
for Euclidean distances by subtracting squared distances and taking
v = (1,x,y,z), and for uniformly accelerated flat stations with
hyperbolic optical geometry.

Five vectors in four coordinates have a nontrivial linear relation.
If every grouping occurred, orient one comparison to have the sign of
each nonzero coefficient in that relation. Applying the linear function
would give a sum of nonnegative terms, at least one strictly positive,
equal to zero. For a grouping with everybody on one side we can use
±v₀ directly. All five also hear 79 before 107 in the receipt. Hence the 15 splits contradict this interpretation. The
[Lean theorem](Five.lean) proves this last implication for arbitrary
four-coordinate inputs and linear functionals.

The bound is sharp. Place four callers at the alternate corners of a
cube centred at the fifth caller, all inside the Klein ball. Their
coordinates are the four sign triples of positive product divided by
four. To separate a nonempty proper subset of k vertices from the rest
and the centre, sum their unscaled triples into n. The plane
8n·x = 4−k puts the chosen vertices strictly above it and all other
callers below. Each such plane meets the ball and bisects a pair of
points placed equal hyperbolic distances on either side along a normal
geodesic. The [control](record.json) realizes 14 splits. No plane
separates all four vertices from their mean. Any four affinely
independent callers allow every split by the same plane construction.
Five is minimal for this unrestricted linear comparison test.

## Scope and replay

The archived aperture on release `20261203-electric-seams-v1` agrees
on both cuts. The manifest SHA-256 values are
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`
at radius 3,000 and
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`
at 7,904. The 36 holders are all distinct. All launches are simulated.
The [preparation and engine check](../clock_ring/measure.py) supplies
three balancing stocks per lower, checks the outward sum, and compares
exact rational evolution with the Collider. Each port has both faces at
depth at most three. Leaving the surveyed depth four and returning to
depth three requires at least four moves between faces. The fourth
response uses at most three moves. The argument applies separately to
each leg, so it needs no assumption about the field after the fourth
response from its own launch.

This rules out a common stationary direct interpretation of **these**
first changes even with unknown monotone clocks. It permits pulse
dispersion, other range detectors, moving stations and other effective
geometries. It does not bound the physical Λ or show that our emergent
space has more than three spatial dimensions. The calibrated horizon
identity remains open.

From the repository root with the adjacent Collider checkout run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.range_order
d=model/candidate_laws/reciprocal_seam/openwave/row_28/range_order
python3 -B -m "$m.measure" | diff - "$d/record.json"
python3 -B -m unittest "$m.test_order"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Five.lean")
~~~

The [bounded survey](../quantum_words/survey.py) verifies the two
mounted manifests and rechecks the receipts of all 378 owners.
