# Can spatial curvature explain these returns?

**Level-Indexed Repair v0.1 · 2b · Shared causal order.** Changing
the curvature of a round sphere or hyperbolic space cannot explain
both sets of comparisons below. The same holds for Euclidean space.
This is a test of direct travel between stationary readers at one
speed. It allows arbitrary clock drift and a fixed nonnegative
cost for each reader to send and another to receive.

The test assumes that a report arrives **if and only if** its
date gap reaches a fixed threshold. A missed report can instead
come from the route that the payments took. The result establishes
neither physical curvature nor a failure of a spacetime theory.
The final law remains open.

## A case where fixed costs explain the readings

The [three-arm test](RANGES.md) at r=4 rules out Euclidean travel
without endpoint costs. Give each arm a launch and a reception
cost of 0.96 each. Use three rays at 120 degrees in the plane,
arms at radius 2.96, and witnesses at 2.95 on the same rays.
The centre and witnesses have zero costs. Use speed one and date
each close by its index. The following table compares the
thresholds with integer gaps between recorded closes.

| Pair | One-way threshold | First integer gap |
| --- | ---: | ---: |
| Centre and arm | 3.92 | 4 |
| Centre and witness | 2.95 | 3 |
| Arm and its witness | 0.97 | 1 |
| Distinct arms | 2.96√3 + 1.92 | 8 |
| Arm and another witness | √(2.96² + 2.95² + 2.96×2.95) + 0.96 | 7 |
| Distinct witnesses | 2.95√3 | 6 |

Use the inward station selected by the first two contacts on
the registered route towards the centre. For every ordered pair
of the seven readers and every k from 1 through 36−2d, test the
[four facts at (k,d)](RANGES.md#what-the-observers-compare),
with d the last column. All 1,080 brackets agree at each
four-unit opening. At two units 128 agree, 921 fail and 31
lack a prefix. The larger tests close this particular alternative.

## Two diagonals

In the same seed-78197 books use the contact map to select four
readers A,B,C,D. Use pairs of contacts as the unit of selection
only. A and C are six from O and twelve apart. B and D are three
from O, six apart and six from both A and C. Choose the first
qualifying (A,C) then (B,D) in address order.

The original complete Level 3 centre 2302 has **no such quartet**.
For a second test take the nearest qualifying centre within six
steps, breaking ties by address. Keep the same choice at two units.
The bounded patch needs no change. Here are all the readings.

| Preparation | O | A,B,C,D | Diagonal and side test | Three arms at r=6 |
| --- | ---: | --- | ---: | ---: |
| Bounded 202 | 1338 | 320, 1330, 3082, 1364 | 140/140 | 87/87 |
| Level 3 | 2274 | 838, 1470, 2534, 2254 | 140/140 | 87/87 |
| Level 3, two units | 2274 | Same | 22/140 | 12/87 |

The three arms at 2274 are 872, 1868 and 2138. The two-unit
opening fails both tests. The counts are overlapping comparisons.
The [reader](four.py) checks these brackets from issued and
received tickets in both directions along every side and diagonal.

| Link from a corner | d | k |
| --- | ---: | --- |
| Each adjacent corner | 6 | 1 and 2,4,…,22 |
| A to C or C to A | 12 | 1,3,…,11 |
| B to D or D to B | 6 | 1,3,…,11 |
| First station two contacts towards O | 1 | 2,4,…,10 |

The roles are names for the comparisons. No angle, ordering
around a loop or midpoint in physical space enters the selection.

## What any stationary interpretation would require

Let D be the sum of the two directed thresholds for a link.
Normalize the largest side D to one. Each diagonal meets this
side at one endpoint. Work only on that endpoint's clock for
each comparison, using the [window sums](RANGES.md#an-inequality-without-synchronizing-clocks).

* Eleven outer windows along the side, starting at closes
  2,4,…,22 and each spanning twelve ticks, sum to the same
  duration as six inner windows along AC, starting at closes
  2,4,…,12 and spanning 22 ticks. Thus D on AC exceeds 11/6.
* The first five outer windows along the side likewise equal
  six inner windows of ten ticks along BD. Thus D on BD exceeds
  5/6. Both equalities follow by exchanging the two sums over
  blocks of two ticks.
* At every corner the five outer windows on the short link
  fill the inner window along a side at k=1. Hence each corner
  cost u (send plus receive) is less than 1/5.

Write L for the geometric distance in round-trip units after
subtracting both endpoint costs from D. Let U=u(A)+u(C) and
V=u(B)+u(D). Both are in [0,2/5]. The squared diagonal sum exceeds

    (11/6−U)² + (5/6−V)².

Each side has length at most one minus its two costs.
Let S be the sum of all four squared costs. Squaring the
four side bounds and adding gives at most

    4−4(U+V)+2S+2UV.

Subtracting this from the diagonal bound gives

    1/18 + U/3 + 7V/3 + (U−V)² − 2S.

Since U²+V² ≥ S and S ≤ (U+V)/5, this is at least

    1/18 + 2U/15 + (32/15−2U)V ≥ 1/18.

Thus the sum of the squared diagonals **exceeds** the
sum of the four squared sides. The smallest margin in
these bounds occurs with zero station costs.

## Two geometric checks

Consider the complete simply connected model spaces with the
usual shortest distances in any spatial dimension at least two.
Use radial distance t from a chosen point and a unit direction n.
The line element squared is dt² + f(t)² |dn|². For the plane
and its higher dimensional versions f(t)=t. For a sphere of
radius R take R sin(t/R) up to the antipode. For hyperbolic
space take R sinh(t/R). These forms also follow by differentiating
the parametrizations (R cos(t/R), f(t)n) and (R cosh(t/R), f(t)n)
with a positive and a negative first squared coordinate respectively.

**Sphere or Euclidean space.** At the centre of the three-arm
test assign each arm its outgoing tangent vector of length equal
to its radius. Since f(t)≤t, mapping the straight segment between
two such vectors to the sphere cannot lengthen it. The segment
lies inside the closed tangent ball of radius πR. At an antipode
choose any minimizing direction. The separation of the two arms
is at most that of the vectors. Their squared separations thus
satisfy the same upper bound as in the
[Euclidean test](RANGES.md#allowing-fixed-send-and-receive-costs).
The three-arm readings violate it.

**Hyperbolic or Euclidean space.** Let M be the midpoint of AC.
Here f(t)≥t and polar coordinates at M cover the whole space.
Taking paths back to the tangent space cannot lengthen them.
Thus distances are at least the separations of their tangent
vectors. A and C have opposite vectors. By the parallelogram
identity,

    L(AB)² + L(BC)² ≥ 2 L(BM)² + L(AC)²/2.

Add the corresponding bound for D in place of B. The triangle
inequality gives L(BD)² ≤ 2 L(BM)² + 2 L(DM)². Hence the squared
side sum is at least the squared diagonal sum, contradicting
the two-diagonal readings.

The arms are essential to the conclusion about spheres.
Take a sphere of circumference 24 with A and C at its poles,
B and D six apart on the equator and O halfway along that
equatorial arc. All ten distances among O and the four
corners agree with the selection lengths. This example
addresses only those five points.

The argument uses minimum paths. It need not survive obstacles,
other topologies, moving readers or different speeds along
different directions. For example, on a regular patch the flat
travel time max(|x|,|y|,|x+y|) for coordinate differences (x,y)
works on both patterns. Take arms (6,0), (−6,6), (0,−6)
and corners (−3,−3), (3,−3), (3,3), (−3,3), each pattern centred
at zero. Use zero costs and dates k. Put each short witness one
unit towards the centre. These examples fit the specified
lengths separately. No joint placement of additional books
or calibration of light has been inferred.
