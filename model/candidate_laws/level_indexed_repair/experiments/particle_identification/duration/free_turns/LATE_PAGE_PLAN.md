# A page for late news

Use level-indexed repair v0.1. The final law remains open. On the [earlier comparison](PAGE_COUNT_PLAN.md) we read a page as evidence that the echo arrived on the shorter path in time. Keep that test intact. Here we reverse the decision.

## 2a · Prepare an alarm for a missing relay

The signed prefixes predict 99 placements at each of Levels 2, 3 and 4 for which a retained page marks the **longer** return, whatever order the receivers use. This came from a separate enumeration with the two outcomes interchanged. Test eleven placements per level on new orders, covering every site and all nine combinations of the two shorter lists.

| Level | First bit | Second bit | Third bit |
| --- | --- | --- | --- |
| 2 | 44, 50, 62, 110, 118, 122, 136, 138, 144, 146, 148 | 166, 188, 224 | 256, 260, 274 |
| 3 | 140, 146, 158, 398, 406, 410, 520, 522, 528, 530, 532 | 48, 102, 124 | 352, 356, 370 |
| 4 | 524, 530, 542, 1550, 1558, 1562, 2056, 2058, 2064, 2066, 2068 | 48, 102, 124 | 1120, 1124, 1138 |

Use zero-based index i in the first list, i modulo three in the second and the integer part of i divided by three modulo three in the third. Keep bits 8 and 16 distant as in the [original experiment](SEAL_PLAN.md). Use hand seed 613 and Python Random(1827 + level) for the independent local priority orders, with the same shuffle procedure as before. Use the same receivers for all four inward settings. Repeat each release with reversed enumeration.

## 2b · Predictions

At W's credit 18, call **four** returns when the pair page for bits 1 and 2 exists and three when it is empty. Compare with the local and remote mark sequences. Expect the same contact words without labels for all eleven positions per level and hand setting. This comparison tests the finite alarm. Whether the reference is an independent physical clock remains open.
