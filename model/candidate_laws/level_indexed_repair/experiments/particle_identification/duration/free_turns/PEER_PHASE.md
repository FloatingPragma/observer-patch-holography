# Can a clock ignore the payments made before launch?

**Only if we allow another source of variation.** On this preparation a change of order at 221 forces a change in one passage through 176 if the two outward travel times keep the same difference. With variable travel times, the same books allow that passage to stay fixed.

This is level-indexed repair v0.1 on the settled bounded Level 202 account q97, seed 1477, with supplied launch settings. The [plan](PEER_PHASE_PLAN.md) keeps the payments used to turn the source. The [records](peer_phase.json.gz) agree under both service orders. The final law remains open.

## 1 · What changed when 221 turned?

We bought three grants at 221. It paid all three neighbours in cyclic order, starting at 270, 176 or 178. It then heard 176, 178 and 270 in that order and paid the same cycle again.

We expected the other homes to record the same release through settlement on all three starts. This held on 74 triples with j below five. On the other 59 triples, 176 paid 221 again and 221 paid the starting neighbour a third time. The 177 affected releases led to a [second detector](PEER_DOUBLE_PLAN.md) and the [two-clock comparison](PEER_SERIES.md).

## 2a · What could 16 predict?

Use j from 0 to 8 and s from 0 to 4. At 52 set the return to \(t=1+j+s\) and test each neighbouring setting within 1 through 13 as well. At the central setting, 16 heard 7 and 29 before paying 7. At the shorter setting it heard only 7 before that payment, at the longer only 29. The [reader](peer_phase_read.py) checks all 399 predictions, including 135 meetings. The late payment leaves these openings intact.

## 2b · Which delay must change?

Take each of the 45 triples with a meeting. Call the second receipts from 221 at 176 and 178 respectively A and B. Follow the first path through 52 and the second through 178 to the same event E, when 7 first hears 16. Use a common additive scale for this comparison. Give matching [local passage descriptions](PEER_MEMORY_PLAN.md) equal positive delays including handling.

Write \(L=E-A\) and \(R=E-B\). The path sums give \(B-A=L-R\). All three R lists agree. Starting at 270 or 176 also gives the same L list. Starting at 178 changes one term in L. At 176 one more receipt from 221 was parked during setup. The changed term runs from A to the receipt of the response at 223. Both ends have the same local histories since release through this passage.

Assume that the travel time to 178 minus the travel time to 176 is the same on the two starts. The second issue to 176 precedes the second issue to 178 on the 176 start and follows it on the 178 start. The difference \(B-A\) is therefore strictly larger on the 176 start. The R terms agree, so the passage through 176 must be **shorter after the extra parked receipt**. No rule using just those two histories since release can give both delays with that travel assumption.

A control drops the assumption. Assign each receipt a comparison date \(32k+i\), where k is the order label constructed below and i the incoming slot, from zero to two. Tied receipts are in increasing slot order. Put the issues of label k at \(32k-16\) plus strictly increasing fractions between zero and one in local order. Travel is positive. Each passage now takes 32 plus the difference in incoming slots, independent of setup. The records alone cannot identify a change in handling.

## How long can the return to 135 take?

For the [corrected flights](PEER_SERIES.md), the return B at 135 has the sharp range

\[
 \frac{B_{n,m}}{g}\in(n+m-18,\infty)=(9+d,\infty).
\]

Here g is the common positive increment. We have \(B_{n,m}=C+T_1+U_{17}+(n+m-18)g\). Each of the first three terms is positive. To show that the strict limit is sharp we need compatible dates for every release at once, including all the matching delays. Even a single uniform travel time suffices.

The [integer check](peer_series_limits.py) uses 833 releases. It includes the earlier 83 untriggered comparisons, the 275 [pulse settings](PULSE.md), the 399 rotations, the 44 tests of the second route and the 32 flights. It verifies all 118,521 passages in 1,925 classes.

1. **Start with one possible assignment.** Give each delivery an integer label k increasing by one per passage and never decreasing in a local book. Ties within a book are between two issues or two receipts. Group deliveries by directed contact and whether the receiver heard that payer during setup. Within each tie require the later group to have greater height h. The longest chain ending at each group gives heights from zero through four. Put each receipt at \(32k+h\) and each issue 16 earlier. These are witnesses to consistency, with no scheduler dates used as readings.
2. **Approach the lower limit.** Shift both ends of each delivery together. The [table](peer_lower.csv) gives a positive integer change for 49 passage classes and zero for the others. Each row identifies a class by an incoming receipt and the resulting delivery in one release. To recover shifts, start at zero. Require nondecreasing shifts in each journal. For a change w from a to b require the shift at b to be at least that at a plus w, and that at a to be at least that at b minus w. Raise deficient entries until all inequalities hold. The reader checks every equality directly. Multiply the shifts by any \(x\ge0\). This adds x to g and \((n+m-18)x\) to B.
3. **Lengthen the return.** In all 32 flights move the first payment from 170 to 135 earlier by any \(y\ge0\), including both its issue and receipt. It comes first in both books. This adds y to B and leaves g unchanged. The reader verifies equal changes on every occurrence of each passage class in the full pool.

The combined assignments preserve strict local order and give

\[
 \frac{B_{n,m}}{g}=\frac{64(n+m+15)+(n+m-18)x+y}{64+x}.
\]

At zero y this approaches the lower limit as x grows. Increasing y then gives any larger value. The same x and y apply across all settings, so the changes between settings remain fixed in units of g. To determine a duration for that return, an independent comparison must distinguish these assignments. Proper time remains open.
