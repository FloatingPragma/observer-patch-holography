# Duet

[Specification](SPEC.md) · [Executable law](candidate.py) · [Scorecard](SCORECARD.md)

Duet is a local repair law. Two observers can act together when both
answer **ready**. The same comparison sets the chance of a tick on
each observer's clock and advances the phase of a quantum system it
carries. From the records of these exchanges, observers can build a
candidate picture of a curved three-dimensional interior and follow
motion in it on their own clocks. The final law remains open.

## What the observers do

On the smallest complete sphere, 20 observers each have three neighbours.
Each observer keeps a load, a work reserve and a five-level quantum
system called a hand. A pair can redistribute load or transfer half a
unit of reserve. Five observers around a face can recover work stored
in their shared links. Which comparisons are offered is random.

If the reserve is $Q$ and a hand level has score $g$, the chance of a
ready answer on that level is $\exp[-(Q-g)/16]$. A larger reserve slows
the clock. A ready answer counts as one local tick, even if a partner
waits. On two levels the same answer advances their relative phase by
$-(g_i-g_j)/16$. A wait also leaves a record.

The participants record the comparison, their answers and their earlier
local events. Matching those reports tells other observers which events
had to precede which. They can agree on that order while counting
different numbers of ticks between the same events.

Four variations test what happens when a receiver can spend a
signal's payment. In [Duet Paid](experiments/duet_paid/README.md)
clocks and signals slow by different factors. In
[Duet Rate](experiments/duet_rate/README.md) earlier clock answers
predict later arrivals. In [Duet Transit](experiments/duet_transit/README.md)
the pattern of payments distinguishes two rest terms even when the
total price stays fixed. In [Duet Alternating](experiments/duet_alternating/README.md)
a change of sign sets a local price that predicts a second signal.

[Duet Counterturn](experiments/duet_counterturn/README.md) asks whether
the upper hand can carry a readable clock. The receiver can distinguish
ready answers from waits. The phase per tick changes with the reserve,
and two remote placements of stored work give the same probe readings.

## How two bearings give depth

Consider one extra half-unit of reserve at each of two homes. After the
split the two halves move freely. Observer 13 compares incoming prices
and shared transfers to follow the pair. The observers agree on the
contacts. To turn them into bearings they choose an angular calibration.

1. Assign each home a unit direction from the first three nonconstant
   modes of the contact graph. Neighbours have angular cosine
   $\sqrt5/3$. Changing the common orthonormal frame preserves the angles.
2. For the two directions $n,m$ form $P=(n+m)/2$ and $D=(n-m)/2$.
   The direction of $P$ supplies two angles. Its length
   $r=\cos(\theta/2)$ supplies a radial coordinate from the opening
   angle $\theta$ between the bearings. An opposite pair gives the
   centre. Reunion gives the rim.
3. Retain the axis of $D$. Interchanging the two halves reverses $D$
   and leaves the axis unchanged. Pairs with the same midpoint can
   move differently along and across this axis.

[Duet Shared](experiments/duet_shared/README.md) changes how two
observers draw their ready answers. On both rules the midpoint and
two radial clocks can miss a difference in who receives the payment.
[Keeping both signatures](experiments/duet_shared/SIGNATURES.md)
makes the opening easier to recover.

## Where curvature enters

A transfer from $i$ to $j$ moves the midpoint by $(n_j-n_i)/2$.
Each holder has three possible destinations. At contact, reunion has
a lower probability because the recipient already holds a half.
Correct for this known bias to compare the six directions at equal
weight. The [calculation](geometry/ball.py) gives the normalized
mean squared displacements

$$
18\,\mathbb E_6[\Delta P\,\Delta P^\mathsf T]
= I-KPP^\mathsf T-KDD^\mathsf T,\qquad
K=1-\frac92(1-\sqrt5/3)^2\simeq0.708204.
$$

The geometric interpretation makes a specific assumption. Attribute
the last term to the direction carried by the pair. Read the remaining
radially symmetric tensor as an inverse spatial metric and continue it
between the sampled radii. The radial distance from the centre is then
$\arcsin(\sqrt K r)/\sqrt K$. Spheres of coordinate radius $r$ have
area $4\pi r^2$. This is a ball cut from a round three-sphere of
sectional curvature $K$ in the chosen units.

## Adding the clock

On [240 releases](geometry/CLOCK.md), observer 13 measures total
squared movement per normalized ready count of $2.280\pm0.037$,
against $2.292$ predicted. Both descriptions fit when they account
for the mean motion. The [two charts](geometry/ball.json) even
agree on which pairs lie within a small ball around a face while
assigning different distances from the face centre to the rim.

Observer 13 can count ready answers between identified events. If
the observers can calibrate their ticks to a shared static proper time
$\tau$ and choose units with signal speed one, a simple 3+1D description
is

$$
ds^2=-d\tau^2+\frac{dr^2}{1-Kr^2}+r^2d\Omega^2 .
$$

The reconstruction is conditional. Subtracting the mean step before
forming the tensor gives $K=1$ under the same separation of direction
from geometry. A walk on pairs also reproduces the measurements.
Independent signal returns and clock comparisons would have to select
the physical ranges and time scale. The centre of the chart has yet
to be identified with an observer's path.

Spatial curvature alone gives no gravitational attraction in this
static example. Duet has a measurable source candidate in its work
records. Establishing gravity requires showing how a change in that
same source predicts changes in other observers' clocks, ranges or
free motion at independently calibrated distances.

Two calculations narrow the choice of instruments. For a sum of
[local quantum readings and edge terms](quantum/CONSERVATION.md)
conserved in mean under Duet's random offers for all the stated
openings, the work unit fixes the energy up to constants and opening
loads. A [clock comparison](quantum/RETURNS.md)
shows how a detector can keep a twelve-turn beat when observers select
particular settings. It gives conditions under which the mean reading
converges even after conditioning on the age at return.

## What the payments reveal

[Duet Contrast](experiments/duet_contrast/README.md) asks whether a
clock can recover stored work. In [Duet Split](experiments/duet_split/README.md)
a receiver reads a travelling phase in the payments it collects.
[Duet Race](experiments/duet_race/README.md) uses two clock responses
to predict a reversal when the source changes sides. The preference
depends on which participant reads the stored record and which
payments both sides can afford. Each experiment changes a different
part of Duet.
