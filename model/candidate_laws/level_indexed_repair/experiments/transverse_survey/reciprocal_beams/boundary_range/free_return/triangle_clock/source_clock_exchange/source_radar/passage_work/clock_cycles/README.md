# Bounding a range from two local clock ratios

On bounded Level 202 opening 1503/11, the ordinary grant 36 contains **two successive comparisons with the roles reversed**. First, 13 sees two ticks at 47 inside one of its own. Then 47 sees two ticks at 13 inside one of its own. All six readings belong to the same freely released unit. The paired tickets at senders and recipients identify the two excursions. The same two-sided comparison works on the 26↔13 crossing used by the particle team. [Bilateral tickets and counts](readings.json) · [Price and replacement tests](../README.md)

| Station | Earlier local span | Later local span |
| --- | --- | --- |
| 47 | 1906→1908 | 1908→1909 |
| 13 | 1973→1974 | 1974→1976 |

The earlier span at 13 encloses the earlier span at 47. The later span at 47 encloses the later span at 13. For 26 as caller use 1964→1966 and 1966→1967 in the same two columns.

## Which calibration can the clocks dispense with?

Consider 47's effective stationary description with fixed range $d$ to 13 and propagation bounded by $c$ along the connecting legs. Let $L,D$ be the earlier and later durations at 47 in its own units. Let $A,B$ be the corresponding durations at 13 expressed in 47's stationary time coordinate. The order of the matched events gives

$$A\ge L+2d/c,\qquad D\ge B+2d/c.$$

The first round trip starts and ends at 13. The second starts and ends at 47. Each contains two legs spanning the separation. The dates at 13 bracket real excursions of the unit away from 13 and back.

Suppose 13 independently bounds the ratio of its later to its earlier physical duration below by $k\ge0$. A constant conversion factor from its local duration to this stationary time cancels in that ratio, so $B\ge k A$. Writing $r=D/L$, the two comparisons together give

$$\frac{2(1+k)d}{c}\le D-kL,\qquad \frac{d}{cD}\le\frac{1-k/r}{2(1+k)}.$$

**Both inputs to the dimensionless bound are within-observer ratios.** The clocks can have different unknown units and origins. Positive separation requires $r>k$. Uniform physical ticks separately at the two stations would give $r=1/2$ and $k=2$, incompatible with this stationary reconstruction. Each counted tick remains a valid local reading. To test a physical range, calibrate these two ratios on these particular spans and establish the route-wide speed bound in the proposed reconstruction. A conversion from light-ticks to metres would also require the caller's physical duration scale. [Finite range and lapse implications](ReciprocalRange.lean)

## How many exceptional ticks would the calibration need?

Allow a different lower reference duration $a_h>0$ for each station, with ordinary durations anywhere in $[a_h,2a_h]$ in the proposed stationary chart. Call a tick outside its home band exceptional. In the 64 releases of placement 11, ten distinct single gaps at 47 each enclose two gaps at 13; eleven single gaps at 13 enclose two at 47. All comparisons stay within the individual free release.

Whichever station has the smaller $a_h$, use that station for the outer gaps. Two ordinary inner gaps already take at least $2a_h$, and a positive separation adds a nonzero travel time. Every such triple has an exceptional tick. The reader checks that the triples for each choice of outer station share no tick, so even choosing both standards after seeing the records requires **at least 10 distinct exceptions among 165 observed within-flight gaps at 47 and 13**. The corresponding bound for 26 and 13 is **9 among 162**. Repeating the calculation on each of the sixteen placements gives lower bounds of 7–12 for 47/13 and 6–12 for 26/13. These are certified lower bounds. Counts for different station pairs can overlap. [Finite exclusion](ReciprocalRange.lean) · [Disjointness check](read.py)

As a control for the interpretation, the reader constructs two stationary accounts of all matched transfers in grant 36. Each assigns one arbitrary time unit from issue to receipt and one to the next issue. Both give $L=3104,D=152,A=3120,B=136$ and hence $d/c\le8$ in those illustrative units. With $c=1$, two assignments of fixed site positions give $d=1/4$ and $d=3/4$, and every recorded transfer respects the same speed ceiling in both accounts. Those synthetic dates illustrate the remaining ambiguity. The archive supplies causal order and local clock counts. Independently calibrated durations, physical length, source mass and an acceleration prediction remain open.

Run `python3 -ISB read.py` to reconstruct all 1,024 flights from the [held archive](../../../../../held-books.json.gz) and verify the comparison. Check `ReciprocalRange.lean` with the repository Lean toolchain.
