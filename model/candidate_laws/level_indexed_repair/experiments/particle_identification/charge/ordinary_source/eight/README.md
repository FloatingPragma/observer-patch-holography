# Six donor grants force a test of charge along a single flight

**On the complete Level 202 contact graph, at least one of every six consecutive grants at 33358363 sends its sole payable surplus through 33358366 to 33358361. Five grants can miss.** This gives three working sites on one flight where a constant nonzero stock charge is impossible for every additive conserved meter with a common zero at collectors. The choice of meter can even be made after seeing that flight. [Stock and door classification](../../CLASSIFICATION.md) · [Finite counting proof](Six.lean)

### What the observers recorded (1, 2a, 2b)

Start with one resident per working register. Add one grant at A; allow ordinary service to clearance, then repeat, carrying the doors and receipt books forward. A blank on the settled opening gives no payment. The centre u has exactly three payees: A, the collector and B. Both working contacts are reciprocal. For each of the eight registered grants, the reader follows the sole surplus from A, pairs the two physical tickets for each working payment and checks the final issue reaches a genuine collector.

| Opening | A, u, B | Collector at u | First grant paying u→B | Contact in that flight | u's issue / B's receipt |
|---|---|---:|---:|---:|---:|
| Complete Level 5, ordinary seed 87491 after clearance | 4544, 4385, 8384 | 4390 | 2 | 8 | 813 / 1189 |
| Level 202, all initial doors zero | 33358363, 33358366, 33358361 | 33358365 | 3 | 114 | 3 / 2 |
| Level 5, prepared late passage | 4544, 4385, 8384 | 4390 | 6 | 2 | 2 / 1 |
| Level 202, prepared late passage | 33358363, 33358366, 33358361 | 33358365 | 6 | 2 | 2 / 1 |

The Level 5 ordinary records continue the stock-four opening after 83,561,081 issues. At A, u and B the previously derived complete ternary stock coordinates are $(2,0),(0,1),(1,0)$. Thus a meter selecting the first coordinate actually distinguishes −1 at admission, zero at u and +1 at B on this same flight. Any ternary stock meter nonzero at A gives the opposite value at B. [Complete Level 5 calibration](../README.md)

The two Level 202 acquisitions used resident preparations on a finite part of the physical chart. The independent reader checks every working issue against the full recursive Level 202 chart and its receiving priority, and every final issue against the placement-one collector rule. With the rest of the sphere resident and no other grants, no site outside a measured path can act before that launch settles. This proves transfer of these particular books from the supplied doors; the six-grant guarantee holds even for unknown doors left by ordinary clearance. [Native books](books.json.gz) · [Registered eight-grant test](PLAN.md)

### Why six always suffice, and five can miss

After six inputs A issues at least six times. Each of its three neighbours receives at least twice. Suppose u has not paid B. Its first two issues must pay A and the collector, so A can issue a seventh time. If A now pays u, u's third issue must include B. Otherwise the seventh issue reaches one of A's other two working neighbours for the third time. A full turn at that neighbour includes a payment back to A, enabling issue eight. If this misses u, it reaches the remaining working neighbour for the third time, financing A's ninth issue. A must then have paid u at least three times. Each refund is counted within the serial train through the last clearance. In the successful shot A is the donor and u pays B; intervening contacts from A to u are allowed.

For the sharp control A initially pays its two other neighbours before u. They each route their first two receipts into four separately prepared paths leading to physical collectors. The first visit to u goes to its own collector. None of the first five grants visits all three working sites. Grant six pays A→u→B directly. The actual records verify this on both physical charts.

For any grounded stock coefficient in an abelian group, the full turn at u imposes $3q_u=q_A+0+q_B$. A common value $c$ at all three therefore satisfies $3c=2c$, forcing $c=0$ by cancellation. Observer records of an extended excitation, charge retained in changed doors, or an independently coupled electric probe are outside this bare-stock conclusion. No particle mass, elementary electric unit or conversion from the local receipt ordinals to proper time enters the result.

Run `python3 -IBS read.py` for the independent reconstruction, `python3 -IB acquire.py` to reproduce the archive, and `lean +leanprover/lean4:v4.29.1 -DwarningAsError=true Six.lean` to check the finite inequality.
