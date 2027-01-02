# Do paid returns fix a clock without a steady payer?

**Level-indexed repair v0.1 · 1, 2a and 2b.** The final law remains open. This test follows the [two-slot clock](../PHASE.md). Its calibration depended on a neighbour paying at every visit. We now remove that condition. We tested the rank calculation on prefixes from 63430, 63435 and 63436 after deleting their supplied worker. Those data do not enter the following tests.

## Preparation

Use complete uncut spheres at placement 1. Give each working station one resident. Give even stations only the indicated extra units. No grant follows until the entire opening has settled. Use both work orders. Retain all original payments, including labels. Use each ordinary seed again with intake priority reversed.

| Level | Seed | Extra at each even station | Use |
|---|---:|---:|---|
| 0 | 63445 | 3 | Learn delays |
| 0 | 63446 | 3 | Independent hands |
| 0 | 63447 | 1 | Sparse control |
| 0 | 63448 | 2 | Change supply |
| 1 | 63449 | 3 | Change size |
| 1 | 63450 | 1 | Sparse control |

On the ordinary 63445 bank after settlement, fund 21, 32 and 22 in order with 6,480 units each. Clear each before the next on the same continuing bank. Use only 21's new entries to measure the three directional costs as in the [local calibration](../PROOF.md). Hide grants and other books from that calculation. No such input is available to the timing experiment.

## Questions fixed before the new runs

* **1.** At each station split the opening book into maximal receipt runs and the issues immediately following each. A leading issue run is the launch and has no receipt. We expect every other group to have equally many receipts and issues. Use the actual pairings, including ordinals and labels. Flipping priority should leave the grouping and all payers in each group unchanged, while reversing some receipt orders.
* **2b.** Give each group an unknown date at its close. Assume one fixed positive delay per directed working contact from sending close to receiving close. Do not equate any two delays. Form linear equations from every closed walk through paired groups, traversing a comparison backwards with negative sign. We expect the rank on the dense Level 0 opening to reach 70 for 108 directed contacts and 38 workers. If so, all two-way delays are equal and all relative dates within one connected component are fixed up to scale and an offset at each worker. Test this afresh on the larger sphere. Retain any rank loss on sparse releases. Check whether a delay proportional to directional cost, or its square root, can serve the three arms at 21 under that premise.
* **2a and 2b.** Withhold all of receiver 3's entries. Compare each pair of offers to it made in sender groups joined by a path avoiding 3. Count signed steps along that path. Predict which pair arrives in the same group and otherwise which comes first. Within one group use only the declared intake order. Report coverage, ties when no path decides, and compare with a reader that ignores priority reversal. Make the same test separately at 21 and at every other working station. No date from a visit number, launch index or source book may supply the answer.
* **2a.** On dense runs seek a certified interval at 3 with distinct terminal slots. Check whether any positive [two-slot price](../PHASE.md) can assign the inferred number of steps to such an interval when each pair of contact steps costs one turn. Distinguish the close from the timestamp of the last receipt. Check for an unobserved gap between two successive groups, for which even a correction depending only on the last slot could fail.

The assumptions of constant directed delay and the choice of event at the close are under test. A delay solution may count the service cadence. An operational prediction about grouping or return order does not turn it into a physical standard.
