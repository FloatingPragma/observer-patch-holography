# Which volumes can the same set of payments hold fixed?

On bounded opening 1501, placements 10 and 11 contain exactly the same
596 paid tickets between pulses 8 and 9. Yet from a particular payment
recorded by homes 432 and 371, the rest of the interval contains **279
tickets on one placement and just 229 on the other**, including both
ends. Every one of the 229 belongs to the original 279. No strictly
positive, transferable weight per ticket can assign these nested
regions equal volume. A common three-ticket cross-section of the same
parent interval nevertheless exists. [Pulse preparation](../../README.md) ·
[Ticket identities and certificates](records.json)

## One ruler across nested regions

**2b · The observers' comparison.** The anchor is ticket (432,2,692).
On both placements, 432 issues it at entry 4145, credit 2071, and 371
receives it at entry 4122, credit 2060. Home 45's opening and closing
issue credits are 1932 and 1935; home 66's corresponding receipt credits
are 1963 and 1966. The nested region is the identified-ticket interval
from this anchor to the closing pulse. Its membership is reconstructed
from paid matches and local book order. These are local clock readings
with no synchronization between homes.

For every interior ticket with identical dates at *both* ends, compare
the complete past from the opening pulse and the complete future up to
the closing pulse. Give each ticket one nonnegative weight shared
between placements and sum the weights over the chosen region. This
tests a proposed additive ruler; it makes no assumption of uniform
event density.

| Placements | Parent members | Equal-date interior anchors | Nested regions with different members | Ticket weights forced to zero | Largest strict gap |
|---|---:|---:|---:|---:|---:|
| 2 / 3 | 599 | 597 | 0 | 0 | 0 |
| 6 / 7 | 354 | 344 | 97 | 25 | 12 tickets |
| 10 / 11 | 596 | 592 | 53 | 55 | 50 tickets |
| 14 / 15 | 357 | 344 | 223 | 32 | 13 tickets |

Every difference in this table is a strict inclusion. For nested sets
B ⊂ A, equality of two additive nonnegative volumes requires each
weight on A ∖ B to vanish. Conversely, setting those weights to zero
for every changed nested interval suffices: all surviving members then
match by identity. A **single** ruler matching all four pairs would
have to ignore exactly 100 distinct ticket IDs in the union of these
differences. The four parents include 760 distinct tickets in total.
The other 660 may retain arbitrary positive weights.
The 2/3 control permits strictly positive weights on every member.

There is a sharp quantitative bound. On 10/11 normalize parent volume
to one and require each ticket to contribute at least λ/596, with
0 < λ ≤ 1. The largest mismatch over the 1,184 equal-date nested
regions is at least **50λ/596**. The 279/229 inclusion forces this.
The bound is attained by giving every ticket its floor weight and
placing the remaining 1−λ on an endpoint pulse, whose membership agrees
on every comparison. Thus a uniform ruler incurs 8.39% of the whole
parent volume on one nested comparison. With no lower resolution
floor the mismatch can approach zero; exact equality still requires
the stated zero weights.

## A shared cross-section with the same past and future

Here a cross-section is a set of mutually unordered tickets that meets
every **saturated** chain from opening to closing pulse exactly once.
Saturated means no intermediate ticket can be inserted along a chain.
This definition requires no common clock. A balanced example contains
(259,1,679), (381,1,683) and (641,1,633). Across both placements it
has the same 297 tickets strictly to its past and the same 296 strictly
to its future. Every positive additive measure of each of these three
chosen sets is fixed separately. Within that very same 297-ticket
past, the number of strict order relations changes from 23,507 to
23,503. Source-sensitive order and matching of these three named parts
can coexist.

There are 13 saturated chains on placement 10 and 11 on placement 11.
The three cut tickets account for 6, 6 and 1 on the first and 6, 4
and 1 on the second. To check coverage, multiply the number of paths
to each cut ticket by the number from it to the closing pulse. No path
can meet two mutually unordered tickets. The sums equal the total
on each placement. The replay also removes the three tickets and
checks that the closing pulse becomes unreachable. Enumerating all
strictly interior common cuts gives 16 singletons, 23,886 pairs and
12,608 triples; every such cut has the same strict past and future
members across this pair of placements.

A different reader can give a different result: a uniform distribution
over *chains* assigns the middle ticket a share 6/13 on placement 10
and 4/11 on placement 11. The recorded order fixes that difference of
14/143. It supplies no physical reason to sample chains uniformly.

The finite stationarity theorem needs proper spatial volume fixed for
the particular region and admissible variation it tests. It does not
require every nested pulse interval to keep the same volume. The
excluded ruler is one that assigns strictly positive transferable
spatial-volume weight to every paid ticket **and** declares all these
equal-date nested regions fixed. The common cross-section supplies a
specific target for independent calibrated transverse ranges; its
three ticket identities alone give no proper three-volume or boundary
area. [Fixed-volume stationarity](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)

Run `python3 -I -S -B check.py` here with Python 3.10 or later.
[Reader](check.py) · [Registered comparisons](PLAN.md)

Observers 45 and 66 [receive and exchange the three cut reports](paid_cut/README.md) along with 434’s positive source reading. First-arrival dates and tickets agree across the two placements at 679 jointly informed homes.
