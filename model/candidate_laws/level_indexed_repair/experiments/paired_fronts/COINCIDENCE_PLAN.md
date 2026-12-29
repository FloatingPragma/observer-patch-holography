# Can two coincident arrivals date an interval without a steady clock?

On level-indexed repair v0.1, all 8,208 three-mark tests in the
[rate comparison](RATE_PLAN.md) give the unit slope with binary
delays. Only 50 determine it separately with continuous delays from
zero to one. Test whether a steady clock is needed at all. The
final law remains open.

## 2a · Use the actual receipt

Keep the earlier measured panel ranges, a common launch and the
hypothesis that a first arrival at range d falls in [d,d+1] in
signal units, up to a common local offset. If two marks at ranges
d and d+1 first arrive **on the same receipt**, the two intervals
meet only at d+1. Two such receipts therefore fix a duration with
no constant-rate assumption. Widening the delay allowance by h at
the upper end permits the duration to vary by up to h either way.
The signal calibration and common launch are apparatus premises.

Use the [motion](MOTION_PLAN.md) opening and seed 1477. Select
placements from reachability in the previously measured contact
books. These are deliberate examples, not a random sample. Replace
the three marks by four, ordered in two pairs below. Run the law to
settlement, reverse traversal, and check the same payments without
the bits. Record first arrivals and their original payments. Run
each placement with no missing units as a control. The shorter path
should then deliver each nearer mark a block earlier.

## 2b · Predictions from the previous books

| Panel | Withdraw at | First pair | Second pair | Receiver and predicted receipt numbers |
| --- | --- | --- | --- | --- |
| 3 | 2282, 2302 | 2302, 2284 | 2282, 2280 | 2276 (5,8), 2290 (5,7), 2190 (7,10), 2198 (9,10), 2202 (7,10) |
| bounded 202 | 1120, 1334 | 1116, 914 | 1334, 1332 | 1120 (3,5), 1122 (7,10) |

Each receiver should find one signal unit between the two receipts.
Compare blocks of receipts and raw receipt counts. Do the comparisons
at each receiver before pooling any readings.

Also target **two distinct receipts** tied to the same signal date.
On Level 3 withdraw at 2274, put the pairs at (2272,2198) and
(2274,2230) and read 2276. On the bounded 202 panel withdraw at
1116, put the pairs at (1334,1332) and (1338,920) and read 1116.
Both pairs should first arrive in the second block, one pair on
each of its first two receipts. This tests whether every receipt
can advance the signal clock strictly. It also tests how much the
duration inference depends on the sharp delay bound.
