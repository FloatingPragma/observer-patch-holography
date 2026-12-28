# What must have been funded when several sources can pay?

**The two waiting observers can require funding near them even when neither knows the total or how many sites contributed.** When observers 0 and 5 received **9,530 and 1,788** payments, those two numbers required at least **12,355 units admitted at station 7**. Their other measured pair, **9,545 and 1,848**, required at least **14,872 units admitted at 3 and 7 combined**. We reproduced this second pair without any grant at 3. [Enrolled tests](PLAN.md) · [Certified bounds](readings.json) · [Native mixture records](mixture.json.gz)

### One pair, two different preparations

On the [same bounded Level 202 opening](../README.md), fund 15,182 units at 7 and 1,848 at 18 before either pays. Keep 0 and 5 waiting. Whether the laboratory services 7's budget first or 18's first, both gates reach the same final credits as the original 16,384-unit release at 3: **11,501 at 0 and 3,784 at 5**. The mixture was found by fitting integer budgets to the two observed totals and then running the native transfer law. The independent comparison below includes the previously selected forwarding observer 19.

| Observable | Sole source 3 | Mixture of 7 and 18 |
| --- | ---: | ---: |
| Receipts at waiting 0 and 5 | 9,545 and 1,848 | 9,545 and 1,848 |
| First new payer heard at 0 and 5 | 3 and 12 | 7 and 14 |
| Receipts at forwarding observer 19 | 11,467 | 2,631 |
| Contributions to 19 from 34, 8 and 6 | 3,093, 5,838, 2,536 | 746, 561, 1,324 |
| Outlet payments on all 430 registered doors | 4,991 | 5,637 |
| Total work reconstructed from outlets and waiting gates | 16,384 | 17,030 |

Observer 19 remained free to pay throughout. Its increase in receipt credit is witnessed separately by each of its three payers' outgoing counts. The blank gives zero. The ambiguity applies to the two waiting **totals**. Each waiting observer can already distinguish these preparations by the payer at its first new entry, and 19 can distinguish them by its total alone.

The 430 outlet doors belong to **326 distinct working payers**. They report outgoing payments on those doors, including zeros. Once the forwarding sites have returned to their original holdings, these payments plus the two waiting receipts account for all grants since opening. For the original release at 7 the corresponding figures are 5,066 outlet debits and 9,530 + 1,788 waiting receipts, giving 16,384 units. The proof assumes no uncounted admissions or outstanding interior work.

### What two counts alone force

Each row gives a certified lower bound on the number of funded units, allowing arbitrary nonnegative funding at all 6,424 forwarding sites. The first number permits any opening door directions. The parenthesized number uses the directions calibrated from earlier paid records. The bounds need not be optimal.

| Observed pair at 0, 5 | At 7, unknown total | At 3 and 7 combined, unknown total | At 3 if the total is 16,384 |
| --- | ---: | ---: | ---: |
| 9,545, 1,848 | 0 | 14,872 (15,014) | 7,778 (12,186) |
| 9,530, 1,788 | 12,355 (14,338) | 16,095 (16,237) | 0 |

The last column becomes an observer-based inference when the outlet payers pool their books as above. For the first count pair a mixture excluding 3 must use **at least 16,429 units** even allowing every opening direction. The witnessed mixture uses 17,030.

### Finite implication

Solve the two killed Dirichlet systems directly on the measured contacts with gate values (1,0) and (0,1) and collector value zero. The sparse solve is rounded to integers. The independent cold reader uses their integer residuals and the published positive barrier to enclose the true harmonic values. It verifies those enclosures against the earlier Green-column construction. All 6,424 sites are checked. When exactly one site was funded the measured pairs admit only 3 at integer doses 16,349–16,416 or only 7 at 16,348–16,415, respectively. Those dose ranges are necessary intervals.

For a linear combination of the two harmonic fields, call its value at a site *f*. The difference between the measured combination of gate counts and the sum of *funded units × f* over funded sites is the sum of the door remainders at all forwarding sites. Every complete three-door turn cancels. Any starting side leaves at most the largest absolute neighbour difference. With known initial side *k*, the one-sided bound is the largest of zero, its first difference and minus its third difference. Both bounds apply **once to the whole exposure**, including all sources. The reader propagates the uncertainty at both ends of every difference.

The ratio of the two harmonic values is greatest at 7, followed by 3 and 18; its minimum is at 14. For a lower bound at 7, use gate 0's count minus 5.163454 times gate 5's. Every other forwarding site contributes at most zero to this score. The observed value above the finite remainder must come from 7. A coefficient of 3.753948 gives the analogous bound on 3 and 7 combined. When the overall dose is measured, the count at 0 plus four fifths of the count at 5 separates site 3 from every other per-grant score. [Exact checks](check.py)

The calibrated contact graph, common opening, waiting gates and clearance are hypotheses of this finite comparison. It measures where work had to be admitted on the prepared patch. A force or physical-distance law requires a separate observer comparison.

Run `python3 -IBS check.py` for the cold certificate. Run `python3 -IB direct.py` to repeat the independent sparse solve, `python3 -IBS search.py` for the bounded integer search, and `python3 -IB acquire.py` for the two native mixed-source acquisitions.

Observer 19’s third receipt count gives a lower bound of **14,065 units at station 3** on the original release. This holds for every positive mixture at the forwarding sites with the total unknown. [Three-observer bound and control](passive/README.md)
