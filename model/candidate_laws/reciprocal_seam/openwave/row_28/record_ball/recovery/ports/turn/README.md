# Which sky predicts a gateway pointer?

**The booked labels distinguish two fixed charts. They leave the horizon unresolved.**
On three completed exchanges the midpoint rule predicts the recorded
launch and destination. The equal-area rule with the same registration
misses both. On a fourth the two predictions agree. Rotating the whole
second drawing recovers every reading.

[Selection](DESIGN.md) · [Exchanges](bookings.json) · [Results](record.json) ·
[Replay](read.py) · [Checks](test_turn.py) · [Turn bounds](Turns.lean)

## What observers can compare

For both Level 202 surveys of release `20261203-electric-seams-v1`,
the replay checks the manifest hashes in the results and the same
eight material records. Read the slot, signed chart, two physical ports
and two sharp pointers from [bytes 23 to 28](../../../../../../coupled/row_schema.json),
numbering from zero. Check the reverse slot at each peer.

| Sender | Peer | Recorded and midpoint | Equal area | Signed chart on both |
|---|---|---|---|---|
| 1597150791 | 1597150788 | 8 → 10 | 3 → 0 | 31 |
| 1597150843 | 1597150840 | 10 → 8 | 0 → 3 | 31 |
| 1597172108 | 1597172111 | 10 → 8 | 0 → 3 | 30 |
| 1597151106 | 1597151107 | 2 → 1 | 2 → 1 | 30 |

The [carrier](../../../../../../coupled/coupled_run.cpp#L216-L228)
sets the launch from the registered contact and computes the destination
on the **sender's row**. The peer's triple checks the port convention.
There is no second independent arrival detection here. The surveys
overlap. The selection used known addresses near observer 0, key
1597151118. The result tests the [declared assignment](../../../../../../../../experiments/mamenas_visser_formation/lss202_geometry/topology.py#L116-L219)
used for the geometry. All material records are from Reciprocal Seam.

The signed chart is a change of local frame. Use the
[proper action](../../../../../../coupled/gauge/pointed_chart.py)
selected by the three predicted port names and the involved port.
Apply the sender's action then the inverse peer action. Store the
lower-to-higher owner convention and one orientation bit. These charts
alone cannot decide between the drawings.

## A separate readout of the label

At Near and Far use the first changes from
[catalogue event 30004791520251](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r3000&id=30004791520251)
and its 27-face replay. For each drawing assign ports to the positive
and negative neighbours using their addresses. Use the magnitude of
the change and the colour signs to forecast the seven detector bins
withheld from the [marker decoder](../marker/README.md). Compare with
simulated material counts. These probabilities were never logged in
the original survey.

At Near both drawings send the positive change to 1 and the negative
one to 3. At Far the positive port is 3. For the negative port, 10
gives −7.30879118 × 10⁻⁶ at bin 10 while 0 gives +1.89460365 × 10⁻⁶.
The first agrees to within 10⁻¹³ at every unused bin. Their separation
at bin 10 is 9.20339483 × 10⁻⁶, so absolute uncertainty below half
that separation suffices for the two fixed forecasts. This readout
shares the contact convention. A local contact need not point at
the source.

## Why pitch is unresolved

Compute both [sky assignments](../../screen/README.md) on the full
202-digit address. Use the normalized sum of the three midpoint
corners or the equal-area image of the flat centre. For centre n let
x be the normalized cross product of the polar axis with n and
y = n × x. A peer n′ gives b = |n′−n|/2 and unit chord components
(t₁,t₂,−b) on x,y,n. Maximize the sum of the three dot products
with distinct unit port vectors over all 1,320 assignments.

Test a hypothesized static round shell of lapse q. In the
[spatial construction](../../../../normal_transport/README.md),
the two points are (s n,q) and (s n′,q), where s² + q² = 1.
Project the second on the tangent space of the first. Dotting with
(x,0), (y,0), (q n,−s) and dividing by 2bs leaves (t₁,t₂,−qb).
Normalize that triple. At q = 1 use the chord limit. This derivation
applies to spatial directions, with no optical conversion presumed.

The midpoint winner is unchanged for **every 0 < q ≤ 1**. The
runner-up replaces 8 with 9 or 10 with 11. The port vectors differ
only in the sign of their last component of magnitude z. The score
gap is exactly 2bqz/√(1−b²+q²b²). At q = 1 the least such gap in
the eight records is about 5.86 × 10⁻⁶². At zero there is a tie,
so even the horizon assignment allows the same labels with a suitable
tie convention. For the fixed equal-area map the winner is unique
even at zero.

The [interval calculation](../../screen/ruler/sky.py) bounds all
other competitors over [0,1], with independent pitch allowed on
each leg for the bound. For the bookings the minimum separation
from these competitors exceeds 0.0324 on the midpoint map and 0.0557
on the equal-area one. Divide stored margin endpoints by 10⁹.
For the chord score gaps also divide by 10⁶² on midpoint and rotated
panels. The equal-area chart uses a bracketed angular inverse.
The test also projects directly on a three-sphere at q = 2/5.

Rotate the entire equal-area sky about its direction for observer 0
with cosine 4/5 and sine 3/5. Apply the unchanged polar rule. This
common rotation, chosen after inspecting the alternatives, recovers
all registered labels and both pulse predictions. It changes the
registration and earns no predictive credit.

Even fixing the axes cannot determine an arbitrary equal-area map
from finitely many centre labels. Inside the common open root face
move the finitely many distinct centre images to their midpoint
positions by an area-preserving rearrangement. First move them to
unused temporary positions and then to their destinations, one by
one, avoiding every occupied position. For each move cover a path
by small area-coordinate discs. In a disc a linear Hamiltonian
generates translation. Multiply by a smooth cutoff equal to one
around the short segment and zero near the rim. The flow preserves
area and fixes the other points. Composing these moves fixes the
root boundary and all cell areas while matching the sampled centres
exactly. Refined edges may bend. Observations of the edges or a
restriction on the admissible interpolation would be extra information.

## Three closed comparisons rule out one spatial interpretation

Compose the chart actions on three [enrolled rings](../../../../normal_transport/stations.json).
Each has six actions numbered 15 and returns all twelve labels unchanged.
These are predictions from recorded triples. The survey did not carry
a gyroscope round the rings. Changing frames at the stations conjugates
each full return and leaves identity unchanged.

Suppose the complete return is spatial parallel transport on the same
round two-sphere, for example a totally geodesic equator of the spatial
slice. Assume three simple boundaries with positive disjoint interiors.
By Gauss–Bonnet the turn modulo a whole revolution is the signed integral
of Gaussian curvature divided by 2π, hence twice the enclosed fraction
of the sphere. Even curved edges give this transport law. Identity
requires a positive integer number of turns, so two such regions use
at least the whole sphere. A third cannot fit. This excludes that
interpretation without assigning a geodesic shape to the hexagons.

With error at most ε turns, where 3ε < 1, at least one fraction must
be at most ε/2. Otherwise each needs at least (1−ε)/2. A positive
lower bound on all three areas is required to use this exclusion at
finite precision. [Lean](Turns.lean) checks the arithmetic after the
transport formula. The physical connection, proper area and absolute
curvature stay open.

Run from the research root. Append `--mounted` and the release observations
directory to verify the eight records against both surveys. The
[marker replay](../marker/README.md) checks the source and listeners.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/ports/turn
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.ports.turn
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Turns.lean")
~~~
