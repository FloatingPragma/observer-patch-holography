# A mark delivered before the turn

**2a and 2b · OW-02/03 control.** Observer 12 need not send a new bit to distinguish [the two reversed orders](../README.md). The ordinary repair already carries an earlier reading of Ada’s clock. Making 3 the second reader records that mark in 3’s journal before its first echo starts. In a six-trial comparison, the mark tells 3 both how many passages the echo takes and whether W has already heard from 28.

[Native check](check.py) · [Readings](SIGNAL.json) · [Original books](../../../books.json.gz) · [Mark update](../../../../../../service.c)

## What changes in the instrument

Use separate copies of [the occupied Level 0 opening 5007](../../../README.md). Try a grant at each of the 38 workers, clear, then probe at 18. On separate copies designate 11 (the default), W (35), or 3 as Ada’s second reader **from the opening**. Reader placement is supplied. Every compact entry, including direction and mask, agrees across placements. The five source bits already have their maximum value at clearance.

A payment passes on the latest known credits of the two readers by taking maxima. Only the designated readers log the peer reading at each receipt as `latestForeignCredit`. At an ordinary relay the check inspects the current maxima before its next issue. It assigns no permanent record of the old maxima to that relay. No run combines two choices of the second reader.

## Can 6 know which payer reached 12?

There are nine releases with the turn 3 → 6 → 9. When W is the second reader, Ada records W’s latest delivered credit at her credit 102. Her reply reaches 3, then 6. All nine times, 6 holds the same W mark before paying 9.

* A mark of 55 means 12 heard 15 at credit 92. This occurs on grants 28, 31 and 36.
* A mark of 52 or 54 means 12 heard 3. This occurs on grants 4, 6, 9, 21, 22 and 35.

The mark distinguishes the original alternatives **before** the proposed wait. The threshold works on these purchases because the routes differ. A stale 52 does not tell Ada that W has only 52 receipts. W already had 54 at the opening cut.

## A prediction from 3's own journal

Keep the six trials in which **6 received from 21 at credit 94**. This preparation check uses 6's record. The next payment is 6 → 3. Across all six, the seven workers on the [shared return](../README.md) have identical compact books through the probe. With the default reader, 6 knows Ada's different marks at credit 94, but at credit 95 all six copies hold the same pair (102, 99).

Designate 3 as the second reader instead. Observer 3 now records the earlier Ada mark at credit 98. The table predicts the first two echo lengths as passage counts. W's column asks about a new receipt from 28 by credit 98 at 3. It checks the first contact of [W's job](../../../README.md), without requiring completion.

| Ada mark at 3 | Grants | Gaps at 3 | Gaps at 4 | W heard 28 | Extra wait at 3 for the fit below |
|---|---|---|---|---|---:|
| 99 | 21 | 14, 2 | 12, 4 | No | 28 |
| 100 | 22, 35 | 10, 2 | 24, 4 | No | 12 |
| 101 | 28, 31, 36 | 2, 2 | 28, 4 | Yes | 0 |

**The preparation check matters.** On grants 4, 9 and 28 the entire expanded journal at 3, including Ada’s marks and the later probe, is identical. The first echo at 3 takes 6, 12 and 2 passages respectively. The reading at 3 alone cannot decide which occurred. The earlier payer at 6 distinguishes the six-trial preparation from the two outsiders.

## Which waits still fit?

Give each passage one unit. The [two-trial fit](../README.md#a-quantitative-test-and-an-escape) adds 12 at 3 → 12 → 3 and 28 at 3 → 6 → 9 when the W mark is at most 54. Grants 22 and 35 break it. The gap pairs are then (10, 2) and (52, 4), versus (14, 2) and (40, 4) on the other four.

With 3 as reader, keep the extra 12, add 4 at 10 → 1 → 10 and use the table's wait on 0 → 3 → 6 in place of the wait at 6. The mark at credit 98 is already in 3's journal at the decision on credit 100. All six trials now give (14, 2) at 3 and (40, 4) at 4. The three-passage bridge takes 31, 15 or 3. Thus even requiring the same clock ratios on identical compact books allows this local timing fit once the delivered mark is used.

Run `python3 -IB check.py` here with NumPy and a C compiler. It checks the archived receipts, executes the unmodified kernel on both intake priorities and both traversal orders, and verifies the table. This retrospective comparison establishes delivery of information. The waits are fitted duration assignments outside the kernel. No elapsed time, energy conversion or full OpenWave row follows from them.
