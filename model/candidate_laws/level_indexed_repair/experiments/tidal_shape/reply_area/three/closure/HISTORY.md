# Predicting the next report from a short history

**2a and 2b · OPH-15 and OW-26.** [Community’s pooled comparisons](../../../../../openRSI/community/paired/EXTERIOR.md) recover two central surveys when each sampled cycle is complete. By keeping the order of the reports, six observers outside both neighbourhoods can predict the next central readings **before pooling**. They need 31 registrations on Level 2 or 32 on bounded 202. This removes the complete-cycle sampling assumption for predicting the readings. Which sampling gives the paid work geometry remains a separate test.

[Reader and exact proof](history.py) · [Dated exterior reports](../../../../../openRSI/community/paired/exterior.gz) · [Signed books for disclosure](../../../../../openRSI/community/paired/four_cycles.gz)

## Who reports what?

Use the two twelve-worker [placements](README.md) and one extra unit at position 1 per trial, with clearance between trials. Position 1 registers each comparison by the number of completed grants. At every cut each reporting observer gives its last numbered issue. The first report and the dates of changes suffice. Repeated reports at unchanged workers do not give them extra ticks. These dates are part of the laboratory protocol.

At a cut before a grant, use the listed histories **ending at that cut**. Predict the last door at each of positions 0, 1, 2, 3, 6 and 8 after the grant clears. This gives both X and Y, their neighbours and every contact mark in the [geometry test](README.md). The input excludes all six predicted reports, the opening doors and the cycle identity.

| Reporting positions | Level 2 history | Bounded 202 history | Distinct sufficient histories per placement |
|---|---:|---:|---:|
| 4, 5, 7, 9, 10, 11 | 31 | 32 | 108,990 |
| 4, 5, 7, 9 | 166 | 166 | 108,990 |
| 4, 7 | 861 | 858 | 72,660 |

Each length is sharp for the stated readers and six-door target on the rooted cycles. At every listed length all starts compatible with each history give the same answer. Removing the oldest report permits different answers. The last row illustrates how several possible histories of the full system can still agree on the readings in question.

## Exact implication and replay

Enumerate the 108,990 twelve-door lists without a mutual pair. The [single-grant rule](../orbits.py) partitions them into 126 cycles. Use every cut as a target and key the answer by the preceding reports. Compare all collisions at the stated length and one shorter. The cycles supply a finite dictionary. The user of the dictionary needs only an uninterrupted window, even when windows are chosen with arbitrary weights.

For arbitrary opening doors on this tree, let a never-used door record temporarily stand for the predecessor of the first intended issue. The reader traces all $3^{12}$ starts. At most 38 cleared grants suffice to enter the rooted set, and some starts need 38. A placeholder is unavailable as evidence. If no earlier reports exist, by 243 grants every worker has actually issued. Indeed three visits guarantee a payment to each adjacent worker, every received unit is spent, and the greatest number of edges from 1 is five. Thus $3^5$ grants suffice before beginning a recorded window. This second bound need not be sharp.

On the archive read only the six exterior reports. Never wrap the end around to the start in this test. Open the signed books after making the predictions. Every **105,084** six-door forecast on Level 2 and **104,958** on bounded 202 agrees. These are overlapping windows on known preparations. This tests the reader against the records. It gives no conversion from registrations to elapsed time.

## Why pooling can fail

Reweight three actual cuts of the uniform list. Keep 6 and 8 pointing to Y, hence Y pointing to X. Let 2 point away from X and 1 use an outlet. Take two cuts differing only in whether X points to 1 or 2. Remove one copy of each. Add two copies of the cut with 1 now pointing to X and X to 2. The [replay](history.py) locates all three cuts on each chart.

* The entire joint distribution outside positions 0 and 1 is unchanged. This includes all exterior tables, the two balances at position 6 and its registered outlet comparison.
* The original X menu loses one copy of each available choice. The receiving menu has a single choice. Y is forced to X in each affected menu. Conditional uniformity still holds at both centres.
* On 108,990 cuts the X singles change by $(1,1,0)$, pairs by $(2,1,1)$ and triple by 2. Y’s counts are unchanged. X now fails the Gram identity.

This reweights records within cycles. It makes no change to the underlying law or books. Consequently the earlier theorem needs its sampling condition when applied to pooled comparisons. The ordered reader still predicts the actual answer at each cut with sufficient preceding history. In particular a failure of the geometric test can itself be predicted from records outside the two neighbourhoods.

Run `python3 -IBS history.py` here.
