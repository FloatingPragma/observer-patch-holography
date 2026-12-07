# A smooth curved spacetime for all 379 records

A single smooth 3+1-dimensional spacetime reproduces the full credited order of the four Level 202 observers. The construction classifies all 71,631 pairs with strictly positive margins, including the 5,125 pairs first decided when the observers combine their histories. It also works in 2+1 dimensions. One spatial dimension is too few within the same class of ultrastatic spacetimes with a connected complete spatial slice, even after positive conformal rescaling. [Native records, comparisons and control](thickening.json) · [Four observers and their causal readings](../README.md)

This is an exact embedding of the **order on the sampled events**. Its times, spatial sizes and topology are assigned for the existence proof. An interpretation that also reproduces observers’ proper times, signal flights, independent count density and a physical source profile has additional measurable premises. In causal-set continuum terminology a faithful embedding also requires the prescribed spacetime event density and an appropriate separation of geometric and discreteness scales. These conditions remain untested in this construction. [Bombelli, *Space-Time as a Causal Set*, p. 53](https://www.phy.olemiss.edu/~luca/Papers/Bombelli_1987_PhD.pdf#page=58)

## Construction

Let each recorded event be a vertex of a finite graph. Give each recorded immediate predecessor relation one undirected edge of length one. To an event with version rank $r$ assign the *chart coordinate* $t=9r/8$. This coordinate orders immediate dependencies and supplies slack for the proof. A writer’s record of successive versions specifies a timelike ordering in the construction. Its elapsed proper time requires an independent calibration.

Construct one closed connected smooth Riemannian spatial manifold as follows.

1. For a vertex of degree $k$, remove the interiors of $k$ small disjoint round balls from a smooth sphere of dimension 3. Choose a metric with isometric round boundary spheres and product collars at all ports, modifying the metric inside their collars if needed. Mark a core point, a point at each port and a finite path between each port mark and the core. The connected chambers admit these paths. All ports can have the same radius before the next step.
2. There are finitely many chamber paths. Scale all chamber metrics by a common length factor small enough that each marked path has length at most $1/32$. Join each pair of corresponding ports by the product of an interval of length one with their boundary sphere. Use boundary isometries that match the marks. The product collars give smooth joins without seams in the metric. There is no unused port. In three spatial dimensions the round two-sphere cross-sections give the cylinders nonzero sectional curvature.
3. The geometry is $ds^2=-dt^2+h$ on the product of the real time axis with this compact spatial manifold. Put each event at its marked spatial core at its assigned coordinate time. The same construction in spatial dimension 2 uses a sphere with round disks removed and cylinders with circular cross-sections. Both products have complete spatial slices. Every inextendible causal curve meets each constant-time slice exactly once, since its spatial speed per coordinate time is at most one and a finite-time spatial limit could be extended.

Let $d$ be the shortest unweighted graph distance between two events, and $D$ the Riemannian distance between their cores. Collapsing each chamber to its vertex and projecting each cylinder to its axial coordinate does not increase lengths. Consequently $D\ge d$. Along a shortest graph path, each unit cylinder and its two access paths cost at most $1+2/32$. Therefore

$$d \le D \le 17d/16.$$

A future-directed causal path must spend at least $D$ coordinate time. Whenever the positive coordinate-time difference exceeds $D$, a spatial path of length below that difference can be traversed at speed less than one. This gives a timelike path. Both inequalities have strict margins for every distinct pair in this sample.

* For a recorded ancestor and descendant whose rank difference is $r>0$, a forward chain takes exactly $r$ steps. Every path takes at least $r$, so $d=r$. Coordinate time exceeds the upper distance bound by at least $r/16$.
* For an unrelated pair, order the endpoints by increasing rank and write $r$ for the nonnegative difference. Every undirected path uses at least one backward step. Its length equals $r$ plus twice the number of backward steps, hence $d\ge r+2$. The largest rank difference is eight. The lower distance bound exceeds coordinate time by at least $2-r/8\ge1$.

These bounds cover causal curves that pass through any number of other chambers. The graph with 379 vertices and 976 edges is connected and has 598 independent cycles. Its topology is freely chosen for this existence proof. The Lean file verifies the rank identity for undirected walks, the necessary detour, both separation estimates and the one-dimensional antichain argument’s monotonicity and neighbour-count steps. The construction of the smooth manifold and the distance comparison are the geometric argument above. [Lean arithmetic and graph proof](RankDistance.lean) · [Pairwise verifier](thickening.py)

## What each observer can check

The same spacetime and event assignment are used throughout this table. A timelike entry respects the **direction** of its recorded dependency. Each spacelike entry is incomparable under the credited-supplier reading.

| Credited events tested | Events | Timelike pairs | Spacelike pairs |
|---|---:|---:|---:|
| Observer 0 at local version eight | 271 | 5,910 | 30,675 |
| Owner 1597151106 at local version eight | 289 | 6,447 | 35,169 |
| Owner 1597151119 at local version eight | 239 | 4,718 | 23,723 |
| Owner 1597151113 at local version eight | 307 | 6,588 | 40,383 |
| Four-way intersection | 185 | 3,157 | 13,863 |
| Union | 379 | 10,131 | 61,500 |

The smallest certified positive time-minus-distance bound in the union is $1/16$ cylinder length. The smallest certified positive distance-minus-time bound is one cylinder length. It occurs, for example, between owner 1597150342 at version zero and owner 1597151113 at version eight. Their shortest graph route has ten steps. These are certified bounds on the smooth distances. The finite comparison does not need exact geodesic lengths.

**Control.** Keep the same 379 event identities and proposals for coordinate times. Build the spatial geometry using all enrolled consultations, including those that brought the receiver no newly credited information. On these 379 events that geometry adds exactly 33 causal relations to the credited order and loses none. One addition is owner 1597151117 at version two preceding owner 1597151115 at version five. The all-consultations geometry exactly reproduces its own full 380-event union, including its additional vertex. A physical intervention at a disputed consultation tests which dependence the chosen signal follows. [Disputed-slot intervention](../../../../row_21/signal_order/JOURNAL.md)

## How many spatial dimensions?

All 19 events of observer 0’s earlier version-four diamond lie in the four-way intersection. The comparison rechecks the 81 causal and 90 incomparable pairs on precisely those identities. Four events form an antichain. Three later events each select two members as ancestors, always the central one with a different partner. [Recorded antichain and coordinates](../../../../../observer_tests/causality/order-geometry.json)

For one complete connected spatial dimension the available Riemannian geometries are an arclength line and an arclength circle. In the ultrastatic product an event at spatial position $x$ and time $t$ lies in the causal past of a given target $(y,T)$ exactly when $t+d(x,y)\le T$. Consider an antichain of such events in spatial order. Along either side of $y$ on the line, or along either arc from $y$ to its antipode on the circle, $t+d(x,y)$ strictly increases going outward. Indeed, the increase in the distance term equals the arclength traversed, while the change in time has strictly smaller absolute value because the two events are spacelike. The selected ancestors consequently occupy a contiguous interval in the linear or cyclic order. A selected pair must be adjacent. Each point has at most two neighbours even on the circle. Enumerating all 24 permutations confirms that at most two of the three required pairs can be adjacent simultaneously.

A positive conformal factor preserves these causal comparisons, so the exclusion extends to positive conformal rescalings of those whole products. Within this class the minimum spatial dimension for this union is **two**. The curved 3+1 construction gives the same order and different geometry. One can change all proper durations and volumes by changing the conformal factor while leaving every pair unchanged. The physical OPH attachment therefore needs measurements that can distinguish these possibilities.

## Reproduce

From the research repository root, rebuild the native credited predecessor graph, compare every arc with the archived order, then compute all shortest paths and controls. Supplying the observations mount also verifies the bounded material sample against both registered Level 202 cuts.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.comoving_echo.shared_order.embedding.thickening
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$m"
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$m" --archive "$archive"
cd Lean
lake env lean -j 1 ../model/candidate_laws/reciprocal_seam/openwave/row_28/comoving_echo/shared_order/embedding/RankDistance.lean
```
