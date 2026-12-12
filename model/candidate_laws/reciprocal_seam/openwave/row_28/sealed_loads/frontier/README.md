# How much more can observer 0 learn after the recorded prefix?

[Even the cheapest binary choice](binary/README.md) costs more than the proposed isolated budget if every reached exterior address must retain one local answer.

**Observer 0 has heard from 1,608 of 1,800 addresses on one straight
part of the outer edge at update 7,904.** Keep the complete journal
through this update fixed. With independent offers and loads outside,
except on a conditional set of probability less than 10⁻¹⁰⁰, its final
journal reaches more than 99.7% of the entire Level 202 sphere.

The important distinction for the horizon is what a late observer can
retain. Even granting the route, arrival time and all inlet histograms,
one isolated memory with the proposed quarter-area budget would have
to miss **more than 9.75%** of a uniformly chosen late load question
on the classes below. The ideal renewal journal can answer them all.
These two objects cannot be identified if every such answer is required.

[Design](DESIGN.md) · [Edge reports](sides.json) · [Bounds](record.json) ·
[Reader](read.py) · [Independent checks](test_frontier.py) · [Scalar implications](Bound.lean)

## Precisely which information is held fixed?

Use observer 0 at 1597151118 on the [radius-7904 survey](../../../../runs/level202-r7904/README.md),
release `20261203-electric-seams-v1`. Manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The reader verifies the manifest and the full compressed journal,
including the first 91,149,110 addresses, home loads, versions and
supplier slots. Version zero is the receiver's own home record. There
are 23,099 first receipts at 7,904. The edge file stores each observed
slot times four plus load as a hexadecimal digit. A dash is no arrival
by that version. The three side counts are 1,643, 0 and 1,633.

The [older estimate](../../charge_routes/GEOMETRY.md) concerns joint
failure before any survey. Conditioning on a particular observation
needs a separate proof. Here use the independent preparation branch
with two independent offers of probability 15/16 per bond and load law
(1,5,1)/7. Condition on just the journal fields above. This defines
a comparison ensemble. It does **not** assign probabilities to the
unseen continuation of the keyed simulation. The seed, electrical
outputs, halo records and all other observers' journals are outside
this conditioning.

The [renewal rule](../../../../SPEC.md#renewal-of-an-observer-record)
uses the initial load at each address. A home has the same load at its
first mutual comparison as at preparation. Earliest arrival and supplier
are fixed by shortest enrolled paths and slot order. A path of length
at most 7,904 stays in the ball of this radius in the **fully connected**
carrier. In particular its last step cannot cross an edge leaving the
ball. So the journal event depends only on loads there and offers on
internal edges. The proof below is uniform in their compatible values.
All exterior bonds, including crossings out of the ball, have independent
failure probability p = 31/256. Loads outside remain independent as well.

## From the first receipts to a crossing

Use an equilateral triangular drawing solely to count native neighbours.
The stored key is a suffix of 16 base-four digits, inside a common
level-186 triangle. In units of the final mesh the three barycentric
coordinates of the centre cell's centroid, multiplied by three, are
(21113,112658,62837). The [reader](read.py) sums the integer vertex
coordinates by ascending those digits. All three coordinates exceed
3(3952+1100+4). Everything used locally stays inside the ancestor.

Invert the grid so the centre points up. In lattice coordinates write
U(i,j) for the triangle on (i,j),(i+1,j),(i,j+1) and D(i,j) for the
rest of its unit rhombus. Centre U(0,0). Differences of centroids from
the centre, after inversion, have barycentric components j,i,−i−j in
the order used for the first side. Two moves between distinct U cells
give exactly the six triangular lattice steps. Distance to U(i,j)
is 2 max(|i|,|j|,|i+j|), by moving in at most two adjacent step
directions. No shorter path can leave the ancestor. In particular
j = −3952 with 0 ≤ i ≤ 3952 runs along a straight side. The adjacent
D below every such cell is outside the ball.

Use a lattice rectangle of width W = 1800 starting at i = 1100 on
that side, extending H = 1100 rows down. Its top edges enter the
exterior immediately. We used this band after inspecting arrivals.
There is no selection among unseen bonds. Connect the top to all
1,608 reached cells through their own outward bonds. Count the other
192 top edges as closed for this test. A path exiting through any
bottom triangle suffices.

If none reaches the bottom, colour reachable triangles black and
the others white. Add a black region immediately above the top.
Every separating edge inside and on the top is a missing bond or
one of the 192 gifts to the obstruction. All bottom triangles are
white. At interior vertices and along the open top side the number of
separating edges is even, by going around the vertex. Down each side
there is an odd total number of ends, counting the top corner, since
one starts black and ends white. There are no bottom ends. Some
component therefore connects left to right. Take a simple path in it.

Each edge changes the first coordinate by at most one. Thus this
blocking path has length k ≥ W. At most H+1 starts, six first directions
and five subsequent choices give a crossing failure bound

    (H+1)(6/5) (5p)^W / [(1−5p) p^192] < 2.15 × 10⁻²¹³.

The [enumeration](test_frontier.py) checks the alternative on every
bond assignment of a two-by-two rectangle. There is a real finite
failure case at Level 202. Closing every exterior bond out of the
ball preserves the prefix and prevents escape. Opening all exterior
bonds also preserves it and permits the crossing. The prefix alone
does not logically determine the final journal.

For a seal at 7,905 close **every** bond between the reached set and
its complement. None can have carried an earlier receipt. Closing
just the exits of the geometric ball allows delayed paths inside.
The conditioning includes no requirement that a particular stopping
rule chose this journal for publication.

## Where does a crossing lead?

Put N = 20·4²⁰² and V = N/2 + 2. Draw missing sides of the triangular
mesh. Internal sides here are those with both adjacent owners in the
fully connected ball. Allow them to fail in any pattern consistent
with the reports. All their endpoints lie in the hexagon of lattice
norm at most 3952 + 2, by the two-step description. Enlarge this to
radius 3952 + L + 4 for L = 1024. Use J = 10⁹ as a separate upper
bound on internal sides, their vertices and owners meeting the
enlarged hexagon. For example, the containing square with a margin
of one has fewer than 10(3952+1100+4)² of each, counting at most
three outgoing sides and two owners per lattice point.

An exterior run of L distinct missing sides from any internal
endpoint has probability at most 6J x^L in total, where x = 5p.
This is below 4.4 × 10⁻²¹⁴. Off this event every simple missing
circuit using an internal side lies inside the enlarged hexagon.
So any two owners beyond it lie on the same side of each such circuit.
The crossing reaches one of them at j = −3952−1100.

It remains to count circuits entirely of exterior bonds. Use the
[short disk and bounded differences proofs](../../charge_routes/GEOMETRY.md).
A simple circuit of length k has at most V·6·5^(k−2)/(2k) choices,
since the last side is forced and each circuit has 2k directed roots.
Write c = 6V/(50N). Above L their joint occurrence probability is at
most N c x^(L+1)/[(L+1)(1−x)] below 5.41 × 10⁻¹⁰⁵. For shorter
circuits let F count owners in the union of their small disks.
Each disk covers fewer than 0.35 k² owners. To sharpen the mean,
sum disk sizes, allowing repetitions, as follows.

* For 3 through 11 sides, fix the initial step to (1,0) in a regular
  grid and extend a simple path through all choices. Return only to
  the origin, pruning when the remaining length is less than lattice
  distance. The absolute sum of successive vertex determinants gives
  area in unit triangles. A two-step return contributes zero.
  Multiply the sum by six for initial directions.
* For 12 through 22 sides, count all closed walks without immediate
  reversal, keeping the last direction in the recursion. Multiply
  by 0.35 k². An independent check counts these walks by subtracting
  the forbidden reversals from the adjacency recurrence.
* In these two ranges multiply each contribution by V. Roots within
  22 steps of any original edge need extra care. Add an allowance
  of 60(2²⁰²+1)6²³ such roots times 6·5^(k−2)·0.35 k². All other
  roots see a flat grid within the original face. Multiply the result
  by p^k/(2k). Counting placements that cannot be fully exterior only
  increases the upper bound.
* For k ≥ 23 add 0.35 N c times the sum of k x^k to infinity.
  The [integer counts and rational bounds](read.py) give
  E[F]/N < 0.002953. The change from one exterior edge is at most
  3,000,000 owners by the same disk bound around that edge. With at
  most 3N/2 independent edges, the probability F ≥ 0.00299 N is
  at most exp(−2(0.00299−0.002953)² N/(1.5·3000000²)) < exp(−400).

All owners beyond the enlarged hexagon and outside F are connected.
Otherwise the boundary of one component splits into simple missing
circuits by even incidence. A path between separated owners crosses
at least one circuit oddly. An internal or mixed circuit cannot do
this. A pure exterior circuit must contain one of the owners in F.
The reached bottom triangle cannot itself belong to F. An enrolled
path cannot leave such a disk, and its component contains at least
91,149,110 owners, more than 0.35 L². Thus observer 0 can learn from
more than 0.997 N exterior origins even after excluding the enlarged
region and all recorded addresses. Each supplying neighbour belongs
to this same component. At their own seals they agree on the tagged
loads. Their versions need not agree.

## One unannounced question after the seal

Apply the [detour proof](../../charge_routes/LIFETIME.md) to exterior
failures alone. A cluster of K = 4400 or more failed sides has
probability at most V(1+p)^(5K+1)/2^K < 1.81 × 10⁻¹¹⁰. Internal
failures can be restored to the diagram adversarially. Each internal
side touches at most two distinct exterior clusters, one at each end.
Consequently the largest joined cluster has at most J(1+2K)+K sides.
The detour bound on the enrolled diameter is

    D = 10 [J(1+2K)+K] [60(2²⁰²−1)+19] < 3.4 × 10⁷⁶.

Grant a late observer the graph, the loads in the original ball,
the arrival version and inlet for every address, and the three load
counts in every exterior version and inlet group. Fix the graph first.
The m > 0.997 N exterior loads on the reached component are independent
before revealing their group counts. There are at most (N+1)^(6D+2)
count tables, as two counts fix the third. Apply the
[load argument](../README.md) with δ = 10⁻⁵. Except with probability
below exp(−400), at least 2/7−δ of the loads differ from one.
Each such ordered word has probability at most exp(−r m), where
r = log(7/5) + (2/7−δ)log 5. Thus the probability of these words
in tables with at most exp(0.79628 m) arrangements is at most

    exp[410(6D+2) − (r−0.79628)m] < exp(−400).

All arrangements within a table have equal probability. Adding
the crossing, run, long circuit, cluster and three exponential bounds
gives the advertised conditional risk. On the remaining classes the
logarithm of the number M of arrangements exceeds **0.79389116 N**.

Suppose a single late memory has log dimension at most
S★ = N P★/4 = 0.40774206035 N nats and no other access to the sources.
Select one exterior address uniformly after retention and compare
the answer with its authenticated home record. For mean error e
over the class and the question, the [late question proof](../../late_query/README.md)
gives log M − S★ ≤ m [h(e) + e log 2] even for quantum memory.
At e = 0.0975 the right side falls short by more than 0.00017 m.
The right side increases up to 2/3. Hence **e > 9.75%**. A known
seed, a single fixed question or renewed access changes the test.

## What would that mean for Λ?

If every addressed answer had to remain recoverable in one isolated
de Sitter horizon with log M ≤ 3π/(Λ ℓP²), the nominal constants would
give **Λ < 5.50 × 10⁻⁵³ m⁻²** and **c√(Λ/3) < 39.61 km/s/Mpc**.
These are consequences of a proposed identification of the entire
journal with one physical memory. They conflict with the
[Level 202 area assignment](../../static_cap/README.md) under those
hypotheses. The renewal process specifies what a formal journal can
answer. It does not prove that one observer within that area retains
simultaneous access to all past addresses. The physical identification
and the absolute area of the late observer's horizon are open.
Neither bound is a measurement of cosmic expansion.

## Replay

From the research repository root use the following commands. Add
`--mounted` and the release observations directory to the first Python
command to authenticate and reread the compressed journal. The Lean
file checks the last scalar implications. The geometry, probabilities
and physical assumptions are given above.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/sealed_loads/frontier
m=model.candidate_laws.reciprocal_seam.openwave.row_28.sealed_loads.frontier
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Bound.lean")
~~~
