# Can two coordinated payments look like one particle?

**The two launch registers affect one another on five-contact rings.**
They complete a joint release in 12 payments where two fresh single
releases take 22 between them. The same saving occurs if the first
release finishes before the second starts. And a change to any one
ring hand separates the two catches. The comparison finds a shared
response to an earlier payment and no pairing robust to those changes.

This is level-indexed repair v0.1. The final law remains open.
[Predictions](PAIR_PLAN.md) · [Native experiment](pairs.py) · [Books](pairs.json.gz)
· [Independent payment audit](pair_read.py)

## 1, 2a, 2b · Are the two routes independent?

Use the two lanes of one home. A single issue crosses to the other lane
of a neighbouring home. In a region where neighbouring homes can always
receive opposite colours, lane plus colour modulo two stays constant.
Consequently two releases starting on opposite lanes at one home cannot
use a common working register inside that region. This explains why
a [two-component release](../particle_identification/energy/recoil/equal_impulse/README.md)
can behave exactly like two independent flights.

To make contact possible, go to the
[fivefold turns](../particle_identification/matter/spin/README.md).
Use the rings of finest triangles at all 12 original vertices. Controls
use the rings at all 30 original edge midpoints. Keep a ring if every
ring and outlet register works. At Level 202 this omits vertex 4. Use the
lowest numbered ring home as the source, with one resident per working
register and vacant outlets. Each ring register pays first around the ring,
then out. Nothing else can initiate payment. The Level 202 contact chart
includes all active routes and a quiescent collar. Each run settles with
no payment crossing that collar.

On the first pentagon, registers 0 and 1 are the sources and 6 and 7
the catchers. Give each source one extra unit. Each source first issues,
then receives from the last ring home, then pays out. Register 6 receives
the work launched at 0. With only 0 funded the catch is at 7. Both
catchers read their own first receipt. Matched contacts establish the
funding paths. There is no physical time conversion.

| Guide | Two fresh singles | Joint | First clears before second | One hand turned outward |
|---|---:|---:|---:|---|
| Five contacts | 11 + 11 | 12 | 12 | 110 splits in 110 turns on Level 202 |
| Six contacts | 7 + 7 | 14 | 14 | 300 splits in 360 turns on Level 202 |

A single on a pentagon returns to the opposite lane and needs another
lap to find a door that has advanced. In the joint release the other
source has already advanced that door. Both units exit after one lap.
On the serial release the first unit takes both laps and the next
source pays straight out. The complete directed counts and both
catchers' books agree with the joint trial. **Only the second source's
ordered book changes.** It receives before its first issue. Both serial
orders give this distinction. On the hexagon each route closes on its
own register and both serial orders preserve all payment books.

Turn any single register toward its outlet before launch. Away from
the source, one catch moves there and one stays at the source outlet.
Turning a pentagon source instead causes the other flight to come round,
find the changed hand and turn back one home before exiting. On the
hexagon a change at the source keeps both catches at the same home but
one flight leaves immediately. These are preparation changes. They test
a specified robustness requirement and supply no external force calibration.

| Sphere | Fivefold guides | Sixfold guides | One-sided changes | Separated catches |
|---|---:|---:|---:|---:|
| 2 | 11 | 28 | 446 | 390 |
| 3 | 12 | 29 | 468 | 410 |
| 4 | 12 | 28 | 456 | 400 |
| 202 | 11 | 30 | 470 | 410 |

## How size constrains a common response

Two opposite-lane releases from the same home can first affect a common
working register only if paths of **different parity** reach a common
home. Here is an exact count of possible starting homes before collectors,
holdings and door choices restrict those paths. It concerns a pair of
local releases on an otherwise settled opening, with no controller joining
their histories. It does not bound the prevalence of particles, extended
initial preparations, fields reconstructed from many reports or observers'
ability to compare two separate records.

Let \(N=2^L\) be the number of fine edges per original edge. For integer
\(r\ge1\) and \(3r<N\), allow at most \(r\) contacts on each path. On the
undrained screen the number of eligible starting homes is exactly

\[
  60\left\lfloor (r-1)^2/4\right\rfloor
  \quad\text{out of}\quad 20N^2 .
\]

Removing paths gives an upper bound for the working screen. For example,
at \(r=13{,}952\) and Level 202, the count is 2,919,456,000, a fraction
below \(3.534\times10^{-114}\). This is a geometric fraction. It assumes
no distribution of actual sources. The contact budget is an example,
independent of how observers calibrate duration or range.

### Proof

Joining the two paths at their common home gives an odd closed walk
from the start of length at most \(2r-1\). Conversely, split any such
walk into two parts differing by one step and follow the second in
reverse. They reach the same register from opposite lanes.

Some original vertex has barycentric coordinate at least \(N/3\) at
a corner of the starting triangle, in integer subdivision units.
Extend this coordinate by zero on faces missing the vertex. Its maximum
on a triangle changes by at most one across a contact because neighbours
share a full edge and each fine edge changes the coordinate by at most
one. Every home on the walk lies within \(r\) contacts of the start.
Thus every visited face contains this vertex. The walk lies in its five
triangular sectors.

Inside one sector use integer coordinates along its two radial edges.
Call the triangle with corners \((i,j),(i+1,j),(i,j+1)\) up, and the
other half of that unit square down. Define depth \(d=2(i+j)\) on up
triangles and \(d=2(i+j)+1\) on down triangles. An internal step changes
depth by one and exchanges up with down. Crossing a radial seam joins two
up triangles at the same depth. A path decreasing depth at each step
reaches a central triangle in exactly \(d\) steps. Going round the five
central triangles and retracing gives length \(2d+5\).

For the matching lower bound, a closed walk has an even number of internal
steps, so an odd walk crosses seams an odd number of times. Number the
sectors consecutively along the walk without reducing modulo five. Its
net change is a nonzero odd multiple of five. Choose the positive sense
and call the final index \(k\ge5\), starting from zero.

Fold alternate sectors by reflection onto one triangle. Seam steps now
stay in place. Let the first crossing into sector 1 have depth \(2a\).
Getting to that crossing takes at least \(d-2a\) internal steps. By the
first crossing into sector 2 the walk has reached the opposite radial
edge of the folded triangle. A coordinate has gone from \(a\) to zero
between two up triangles. This needs at least \(2a\) internal steps,
since two successive internal steps change that coordinate by at most
one between up triangles. This bound allows backtracking. The initial
part therefore uses at least \(d\) internal steps. Apply the same argument
backwards from \(k\) to \(k-2\). The two parts are disjoint since \(k\ge5\).
Adding at least five seam steps proves the lower bound \(2d+5\).

Eligibility is exactly \(d\le r-3\) in one of the sectors. At depth \(d\)
there are \(1+\lfloor d/2\rfloor\) triangles per sector. Summing from zero
to \(r-3\) gives \(\lfloor(r-1)^2/4\rfloor\), with an empty sum for
\(r<3\). The corner regions are disjoint under \(3r<N\). Each eligible
triangle has both coordinates away from its selected vertex at most
\(r\), leaving the selected coordinate greater than \(r\). There are
12 vertices and five sectors per vertex.

### Independent checks

[Direct reachability search](reach.py) tests both parities from every
home at Levels 2 through 5 using only the screen adjacency. For each
radius in the theorem it checks the total and separately checks the
onset at the distance from the closest central triangle plus three.
At Level 5, 1,200 of 20,480 starts qualify within ten contacts. This
checks a graph calculation. Only the paid books above test the response.

Run `python3 -IBS pair_read.py` to check the receipts. Use `python3 -IB pairs.py`
to reproduce them and `python3 -IB reach.py` for the geometry check.
