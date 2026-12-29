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

Run `python3 -IBS read.py` for the causal bounds and all bilateral books. In the model’s environment `python3 -IB acquire.py` reacquires the 66 native preparations. [Flight clock and single-event energy](../README.md) · [Earlier timelike-relay premise](../../../../../../joint/flight_interval/README.md)
