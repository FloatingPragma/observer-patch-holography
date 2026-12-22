# Can one clock distinguish a surface from a volume?

**2a · Observer measurements.** An observer can test a stationary
optical surface with **15 timed returns** through five other stations.
Fixed processing delays can differ at every station. They cancel.
The test needs neither synchronized clocks nor assigned angular positions.

**1 · Repair.** Three ordinary L3-157 histories contain **6,278**
uninterrupted signed excursions with an intervening close. No home
has adequate coverage of five relays in one history for this protocol.
**2b · Shared comparisons.** The contact records establish an
eligibility limit. The proposed geometric measurement remains open.

[Plan](PLAN.md) · [Eligibility reader](coverage.py) · [Counts](coverage.json)
· [Timing test](tours.py) · [Controls](test_tours.py) · [Finite algebra](Tours.lean)

## What O measures

Divide six fixed stations into triples X and Y **before** measuring.
One of the six, O, launches and identifies all returns on its own clock.
For each of the five relays i, measure O–i–O. For each of the ten
unordered pairs i,j of relays, measure O–i–j–O in a prescribed order.
Index the fifteen elapsed times by the fifteen pairs of stations.
Use one fresh challenge per tour. Require reports identifying reception
and retransmission at the claimed relays. O must recognize the returning
answer. The full delivered history can then audit its identity.

The optical hypothesis assigns each leg its stationary reciprocal
shortest travel time $d_{ij}$ in one geodesic metric with the usual
topology of the proposed domain. It permits a
common launch and reception overhead $C$, and a turnaround $b_i$
at each relay, fixed across tours in O's units. O's time must be
additive on this scale up to known errors. Include latching, residual
detector delays, deviations from shortest flight and clock errors in
the allowances. The other stations' clocks need no rate model.

Put $w_O=0$ and $w_i=d_{Oi}+b_i$ otherwise. The two kinds of tours give

$$
 E_{Oi}=2d_{Oi}+b_i+C+e_{Oi},\qquad
 E_{ij}=d_{Oi}+b_i+d_{ij}+b_j+d_{jO}+C+e_{ij}.
$$

Both have the form $E_{ij}=d_{ij}+w_i+w_j+C+e_{ij}$.
Even a direction-dependent offset $f(j)-f(i)$ on each leg
telescopes around a closed tour. Unrestricted directional times
or waits depending on both the incoming and outgoing relay remain open.

For every distinct $a,b$ in X and $c,d$ in Y, demand

$$
  E_{ab}+E_{cd} > E_{ac}+E_{bd},\qquad
  E_{ab}+E_{cd} > E_{ad}+E_{bc}.
$$

Require all **18** strict comparisons after subtracting the four
individual error bounds in each. Equivalently use lower endpoints
on the left and upper endpoints on the right. Each sum involves
every station of the rectangle once. All $w_i$ and $C$ cancel.

An alternative instrument could race the three schedules for each
rectangle, each schedule concatenating two tours at O. Launch the
three challenges together with the same intermediate turnaround at O.
If both cross schedules return strictly earlier, the ordering survives
any monotone clock readout that resolves both strict inequalities.
This requires distinguishable challenges, bounded timing errors and
a check that simultaneous signals leave one another's travel unchanged.

## Why the surface fails

Draw the nine shortest paths between X and Y. If paths $ac$ and $bd$
meet, cut both at the intersection. Joining the pieces gives paths
from $a$ to $b$ and $c$ to $d$ with total length $d_{ac}+d_{bd}$.
The shortest within-group sum is at most that total, violating the
first comparison. The second comparison excludes the other crossing.
[Lean](Tours.lean) checks the cancellations and the error inequality.
The strict test also prevents coincident stations by the triangle
inequality for a same-group pair and equality of sums for a cross pair.

Hence independent edges of $K_{3,3}$ would be disjoint. This is
impossible in a plane, a sphere or a planar network. Here is the
parity argument, allowing arbitrary intersections at shared endpoints.

1. Use simple shortest arcs. On a sphere project from a point outside
   their finite union. Arrange the six vertices in convex position
   by a homeomorphism, with the three X vertices consecutive and then
   the three Y vertices. This is possible by moving one point at a time
   along paths avoiding the others. Approximate the arcs in general
   position preserving disjointness of independent edges, which have
   positive separation by compactness.
2. Replace each edge by its chord in turn. The other four independent
   edges form a closed cycle. The old edge and new chord also form
   a closed walk. Two closed polygonal walks in the plane have an
   even number of transverse crossings, counting multiplicity. This
   follows by splitting into simple polygons and counting entries and
   exits. Thus the parity of all independent crossings stays fixed.
3. In the chord drawing every choice of two X and two Y vertices
   contributes one crossing. Nine is odd, contradicting zero.

This excludes a surface on the stated domain, including a small region
whose minimizing paths all stay in one planar chart. **Arbitrary
topology remains a real ambiguity.** A surface with enough handles can
carry a complete finite metric graph without crossings. The [smooth
approximation](../signal_clock/SURFACE.md#a-surface-construction) then
works at any positive tolerance. A positive test would still require
an independent three-dimensional fit and a withheld prediction.

### Why six stations

Every reciprocal distance table on at most five points has an exact
planar weighted network realization. Four points suffice for a planar
complete graph. For five, choose four and name them A,B,C,D so that
$AB+CD$ is the largest pairing sum. Draw them in order A,C,B,D around
a square, join the fifth station to all four outside it, and split
the two diagonals at their crossing Z. Use lengths

$$
 AZ=(AC+AD-CD)/2,\quad CZ=AC-AZ,\quad
 BZ=AB-AZ,\quad DZ=CD-CZ.
$$

Triangle inequalities and maximality make all four lengths nonnegative.
The two diagonal totals are unchanged. Every other path through Z
between its neighbours is at least as long as the original distance
([algebra](Tours.lean)). Thus no shortcut occurs. Contract any
zero-length segments. This proves minimality for travel times determined
solely by the pair distances against the stated planar class. Bearings,
local regularity bounds or restrictions on the geometry change the test.

### Controls

**Three-dimensional example.** Put X at three equally spaced points
on an equatorial circle of radius $R$. Put Y at its centre O and the
two poles at distance $R$. Every margin is at least
$(\sqrt3-\sqrt2)R$. At $R=14$ the [exact rational controls](test_tours.py)
retain at least 0.438 when widening the nominal tours by one unit
each, even with relay waits up to 900 units. The tests show a
**false positive** on a planar grid if a relay adds ten units only
on same-group itineraries. These are metric examples.

**Repeated noisy replies.** An optional [statistical test](tours.py)
requires a common stationary geometry and one fixed partition. In each
block, under the surface hypothesis, the two residual noise sums in
each comparison must be exchangeable conditional on earlier blocks.
For instance, independent draws of a fixed latency distribution at each
station work when each schedule uses the same stations with the same
multiplicities. Correlated congestion or route-specific loss can break
this assumption. Repeat all 15 settings per block. Count unresolved
comparisons, ties and missing replies as failures. Require an underlying
exchangeable timing model before censoring.

For at least one fixed comparison the true margin is nonpositive.
Its conditional win probability is at most $1/2$. With $n$ fixed blocks
and $k$ wins in the least successful of the 18 comparisons, the upper
binomial tail at $k$ with probability $1/2$ is a valid conservative
p-value. All comparisons have to succeed, so no independence between
them is needed. Ten perfect blocks would give $1/1024$. Selecting the
partition, timing rule or stations after observing outcomes requires
separate controls.

## What the ordinary records supply

Use the [verified deliveries](../ranging/view/hashes.json) to homes
0 and 1279. Each active label advances its origin's modular reference
by $\pi/(6\log 3)$. Start at every active close bearing a double or
vacancy. Follow transfers to singles in the recorded slot order. Stop
at any like encounter, cancellation or end of repair. After a departure
visible at the next close, take the first active close back at the same
home O. A possible responder must appear at an intervening close.
The stronger column requires a full additional write held at that home.

| Start | Excursions | At home 0 | Most at one home | Most relays meeting frequency test | Most trips at one home with an extra hold |
|---|---:|---:|---:|---:|---:|
| L3-1573001 | 2,682 | 5 | 17 | 4 | 9 |
| L3-1573002 | 714 | 2 | 5 | 0 | 3 |
| L3-1573003 | 2,882 | 0 | 14 | 4 | 8 |

At a fixed O, each relay needs five separate trips, including four
with another relay. Count all possible assignments and both signs
generously. Even so, at most four relays qualify at any O. The only
home with 15 or more trips is **96 on L3-1573001**. One vacancy at
close 188 reaches 320 on 189, travels through 1248 to 592 on 190
and returns through 144 to 96 on 191. The two middle closes give
potential relay visits. No recorded decision to answer is established.
Trips at different origins can overlap. No independence of trips
is used. The tests verify every eligible step in reverse as well.

The [matched first responses](../signal_clock/SURFACE.md) explained
by distances on the planar half-edge graph cannot yield this witness
if used directly as stationary leg lengths. Later transfers can advance
an apparent response, as in [the four-station table](../signal_clock/TETRA.md).
Clock-rate constraints on [other preparations](../signal_clock/DRIFT.md)
cannot by themselves identify the travel times here.

## First experimental gate

Try one addressed return before commissioning a full table. Require
a randomized launch, a relay action based on its own receipt, a matched
silent control and a returned symbol decoded at O with a declared error
rate. Retain missing replies. Vary the programmed wait and reverse the
relay order. Check stationary overhead and bound the extra latency
independently. Prescribing all transfer slots would put a route into
the apparatus. A field version would need an independently resolvable
outgoing signal and return on the same clock. The [clock and echo
proposition](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
uses light timing with turnaround removed. This test cancels a restricted
class of delays. It supplies no absolute range, expansion, curvature
or coupling to a source.

From the repository root, run the compact record checks and Lean proofs.

~~~sh
d=model/candidate_laws/unison_thread/six_stations
.venv/bin/python -m model.candidate_laws.unison_thread.six_stations.coverage | diff - "$d/coverage.json"
.venv/bin/python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Tours.lean")
~~~
