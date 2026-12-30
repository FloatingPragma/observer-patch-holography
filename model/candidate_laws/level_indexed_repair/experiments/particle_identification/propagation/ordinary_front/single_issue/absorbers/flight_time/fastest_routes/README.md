# Can the fastest source report be one direct light ray?

**Observer 255’s first receipt contains reports from two observers who could not have influenced one another’s reception. It arrives at the earliest depth allowed by the physical contact graph.** In a flat-spacetime reconstruction that preserves and reflects these causal comparisons, the source issue and that receipt must be timelike separated. This gives a clock-independent test of the proposed identification of the fastest contact front with direct light propagation.

### The receipt · 2a and 2b

Source 158 pays 155 once. A spare unit at 155 lets it pass the new source bit to both 138 and 148. Each adds its own prepared identifying bit to its next outgoing report. Their reports reach 252 through 229 and 243 on two internally disjoint branches. After both receipts, 252 pays the initially vacant 255. The two complete routes have five contacts each.

| Preparation | Mask on 255’s first receipt from 252 |
|---|---:|
| Source and relay funded, both branches open | 7 (source plus both branch reports) |
| Gate at 229, or just the single route through 148 | 5 (source and 148) |
| Gate at 243, or just the single route through 138 | 3 (source and 138) |
| Both gates shut | No receipt in the five-visit window |
| Both routes open, source bit erased | 6 (both branch reports) |
| Source grant withheld, relay reserve available | 2 (138 only) |

Changing only 252’s receiving priority reverses the order of the two incoming reports. Observer 255 still receives 7 on credit 1. Clearing either identifying bit removes it from the distal report. Those checks identify the same emission and the same common detection in one run with both paths open. The relay’s reserve pays for the second outgoing transfer. [Protocol](PLAN.md) · [Native Level 202 books](level202.json.gz)

### The causal comparison

Let P be the single issue at 158 and Q the first receipt at 255. Let U and V be the first receipts of the source bit at 138 and 148. Each lies on an actual chain from P to Q. An exhaustive search of the physical graph gives distances 2 from 158 to either branch station, 2 between them and 3 from either to 255. Any influence that visited both branch receipts in succession would need at least **seven contacts**. The fresh report reached Q in **five**. A bit can cross at most one contact per service visit. This rules out influence from U to V and from V to U on these cuts. It uses the visit budget as a causal bound. All four event identities come from paid observer books.

We reproduced all 22 preparations on the bounded Level 202 opening and on complete Levels 3 and 4. The oriented doors and the five-versus-seven bounds hold at every integer level from 3 through 202. At Level 2 the enrolled door at 138 instead reaches 389. This is a mounted local comparison with specified initial work, branches and markers. [Complete Level 3](level3.json.gz) · [Complete Level 4](level4.json.gz) · [Geometry and bilateral reader](read.py)

### What follows in a reconstructed spacetime?

Assume the four records describe distinct point events in a common flat Minkowski region. Require the two measured chains to map to future-causal chains and require U and V to remain causally incomparable in that spacetime. This last requirement matters. Additional effective signal channels, an observer represented by an extended region, or an identification of several native events with one effective event would need their own measurement.

Set $c=1$ and use P as origin. If Q were null separated from P, its spatial distance would equal its time coordinate. For any intermediate event, the triangle inequality bounds the endpoint distance by the sum of its two path distances. Causality bounds those distances by the corresponding time increments. The time increments already sum to the endpoint distance. Equality throughout therefore puts every intermediate event on the same straight null segment, ordered by its time coordinate. The two branch receipts violate that conclusion. Since P can influence Q, their separation must be timelike under the stated reconstruction. This excludes a single straight vacuum-null interval for those endpoints. A photon travelling through relays or along a deflected path can connect timelike-separated endpoints. Curved or multiply connected regions can have distinct null paths between the same events. [Lean proof on the aligned flat null segment](NullInterval.lean) · [Null geodesics and convex normal neighbourhoods, §4.11](https://www.damtp.cam.ac.uk/user/hsr1000/black_holes_lectures_2015.pdf#page=63)

The four positive causal links alone admit a concrete rival. In units with $c=1$, take the coordinates $(t,x)$ of P, U, V, Q as $(0,0),(1,1),(2,2),(3,3)$ and set the other coordinates to zero. All four links hold and P→Q is null, but the chart allows a signal from U to V. Requiring their native incomparability to be physically meaningful rules out this rival. The assignment $(0,0),(2,1),(2,-1),(4,0)$ preserves the four links and both nonrelations. It has a timelike P→Q. These examples concern the four events, and do not supply a geometry for the rest of the sphere.

The order alone supplies no positive numerical lower bound for elapsed proper time. If an independent instrument establishes that the spacelike interval between U and V has invariant length at least $s$, then $c\tau(P,Q)\ge s$ in this flat reconstruction. In the rest frame of P and Q every point of the causal interval lies within spatial radius $c\tau/2$ of the common endpoint position. Two intermediate spatial positions are at most $c\tau$ apart, which also bounds their invariant spacelike separation. A count of two transverse contacts leaves $s$ uncalibrated.

### What does a direct null segment add on six events?

Reading the joint receipt at 255 alongside the branch books of Level-indexed repair v0.1 identifies four interior events. On a direct null segment in one Minkowski region, **exactly four previously incomparable pairs become comparable**. The cost counts unordered pairs among these six distinct events. Every positive native comparison must retain its direction.

| Event | Bilateral payment | Service visit | Mask |
|---|---|---:|---:|
| P, sole issue at 158 | 158 → 155 | 1 | 1 |
| U, first receipt at 138 | 155 → 138 | 2 | 1 |
| V, first receipt at 148 | 155 → 148 | 2 | 1 |
| X, first receipt at 229 | 138 → 229 | 3 | 3 |
| Y, first receipt at 243 | 148 → 243 | 3 | 5 |
| Q, credit 1 at 255 | 252 → 255 | 5 | 7 |

In each joint preparation, every payment occurs once in each party’s book, decoded with its local roster. On visit 4, 229 and 243 pay 252 with masks 3 and 5. Reversing priority at 252 reverses these entries. On visit 5, 252 pays 255 and then 243 with mask 7. Y identifies the earlier receipt at 243. Following both inputs to Q gives the chains P < U < X < Q and P < V < Y < Q within each preparation.

The six-event comparison is a retrospective reading of the [archived two-branch witness](https://github.com/FloatingPragma/observer-patch-holography/commit/62d58eb0a002f3be22e61e0acc7e05b9ad07d369). In the joint preparation the acquisition starts each working register with one unit, adds one at 158 and 155, opens 229 and 243 with one each, and leaves 255 vacant. It sets the next outgoing doors along the two routes, placing 138 first at 155 and 255 first at 252. Only 158, 138 and 148 start with marks (1, 2 and 4). Each of the two priorities runs for five visits. Levels 3 and 4 use complete spheres. Level 202 uses the bounded opening with an absorbing boundary. The reader checks all 22 preparations at each of those three levels. Only the two fully marked, open preparations per archive carry the joint witness. [Acquisition](acquire.py)

Let $d$ count the fewest contacts on the physical door graph. A breadth-first search follows all three doors and checks their reciprocals, including paths the prepared stock, collectors or boundary would forbid. The search from 158 reaches 255 in five contacts. The issue at P consumes the first contact on visit 1. Each interior event $i$ has $d(P,i)$ equal to its receipt visit and $d(i,Q)=5-d(P,i)$. The search reaches all required stations within its radius of five. These bounds and the oriented route doors hold at all 200 integer levels from 3 through 202. The three archives supply the recorded visits.

| Cross-branch pair $i,j$ | $d(i,j)$ | Absolute visit gap | Fewest contacts via $i,j$ | Fewest via $j,i$ |
|---|---:|---:|---:|---:|
| U, V | 2 | 0 | 7 | 7 |
| U, Y | 3 | 1 | 7 | 9 |
| X, V | 3 | 1 | 9 | 7 |
| X, Y | 2 | 0 | 7 | 7 |

An influence from $i$ to $j$ would carry a causal chain from P through both to Q. It would require at least $d(P,i)+d(i,j)+d(j,Q)$ contacts, the fourth column. The reverse order costs the fifth column. All eight exceed the five available visits. This rules out both directions even for receipts one visit apart. Taking the transitive consequences of the two recorded chains therefore gives the entire strict native order on these six events. Of 15 unordered pairs, 11 are comparable and the four in the table are incomparable.

**Lower bound.** Suppose P and Q map to the endpoints of one future-directed null segment and all six events have distinct images. Preserving the positive chains puts every interior point between P and Q. In aligned null coordinates $(u,v)=(t+x,t-x)$, the endpoints have $v=y=z=0$. The cone inequalities from both ends force $v=0$, then $y=z=0$, at each interior point. Thus the points share one generator. Their distinct $u$ coordinates put them in a strict total order. Each of the four cross-branch pairs acquires a direction. Preserving all four nonrelations would exclude the direct null segment. [The on_null_segment lemma](NullInterval.lean)

**Attainment.** Keep P first and Q last. Place each event of rank $k$ at $(u,v)=(k,0)$ for $k=0,1,2,3,4,5$, with $y=z=0$. Future causality is componentwise order in this plane. The 24 permutations of the interior events exhaust every possible total order between these endpoints. Choose two of the four slots for U then X. V then Y occupy the other two. Exactly six permutations preserve the two chains. Each adds exactly the four pairs in the table. The ranks are coordinates supplied for this construction.

**Faithful flat control.** Take P $(0,0)$, U $(1,3)$, X $(2,4)$, V $(3,1)$, Y $(4,2)$ and Q $(5,5)$ in the same null coordinates. Comparing both components recovers precisely the 11 native strict comparisons. Each cross-branch pair has opposite coordinate orderings. Both coordinates increase from P to Q, so their separation is timelike. Flat spacetime thus admits all the native relations and nonrelations on these six events. The four-pair cost applies specifically to their direct-null localization. A reconstruction on more events, its physical dimension and a calibration in observer time remain separate questions.

The [common joining receipt at 252](common_join/README.md) forces a timelike separation in every smooth reconstruction that reflects the measured order. A finite test characterizes the branch orders compatible with a first-light interval.

Run `python3 -IBS read.py` for the causal bounds and all bilateral books. In the model’s environment `python3 -IB acquire.py` reacquires the 66 native preparations. [Flight clock and single-event energy](../README.md) · [Earlier timelike-relay premise](../../../../../../joint/flight_interval/README.md)
