# How finely can one date the recurring records?

**2b.** Keep the original incoming order on the [bounded Level 202 circuit](README.md) of level-indexed repair v0.1. The final law remains open. Under the timing assumptions below the greatest common minimum separation of successive entries is **1/27 of a pilot period**. At that separation the gap between consecutive ordinary receipts in the one-mark class is **22/27 of a period**. Other durations still differ between reconstructions.

## What is supplied

Repeat each ordinary book with period 2P. Keep the [active pilot](../ACTIVE.md), one common positive transit t and an unknown origin per receiving home. The new drivers issue once per door per P, with a free phase for each door. Match each received payment to its issue by payer, recipient and ordinal. Two exits into the drain have issues only. Demand separation at least m between consecutive entries at each home, including wrap, and t ≥ m. The objective of making m as large as possible is a design choice.

For two ordinary receipts with three ordinary issues in a block, let the gap with zero intervening issues depend on the inlet class

    s = 1 + [A ranks before K] − [B ranks before K].

A and B pay in that order. K is the remaining neighbour. Use one price per class and the complement to 2P for the other gap. Call the price for s = 1 by the name v. The two gaps with one and two issues use another complementary pair. At three receipts and three issues use the [original rule](../count_clock.py) with a price for each number of intervening issues. Use equal shares at passive receivers except for the three unequal books below. These are assumptions on ordinary gaps. The new payments between them carry their own order constraints.

## Two closed sums

Take the date of an entry minus the date of its successor. At the end of a block advance the successor by 2P. Replace an issue date by its matched receipt date minus t. For new payments use the door phase for the issue and add t at receipt. Each difference is at most −m. In each list in [fit.py](fit.py) the unknown origins cancel around the list. The reader checks the cancellation and the coefficient of every increment separately.

| List | Terms | Sum | Upper bound |
| --- | ---: | --- | ---: |
| LOWER | 10 | 2P + 2t − 3v | −10m |
| UPPER | 5 | v − P | −5m |

Adding three copies of the second inequality to the first gives 25m + 2t ≤ P. Since t ≥ m this forces 27m ≤ P. At equality t = m and both sums attain their bounds, so v = 22m.

## Two assignments attaining the bound

Use P = 27 and t = m = 1. For the two-receipt class set the zero-issue prices for s = 0, 1, 2 to 9, 22 and 38. Set the one- and two-issue prices to 24 and 30. For three receipts use 3, g, 51 − g and 48 for zero through three issues. At 62795 and 62797 set the short gap to 13. At 63152 put both short gaps at one. Give the remaining passive books equal gaps.

Write a date as an origin plus an offset. An entry at a + x followed by one at b + y requires b ≥ a + x − y + 1. The reader solves these inequalities and checks all resulting dates, including both available reply slots and every new door. Both **g = 28** and **g = 43** work. These are two examples for the first gap at 62737. The [earlier bounds](../ACTIVE.md) apply to a different class with fewer instruments and a different pricing rule.

The seven-driver comparison uses P = 16, t = m = 1 and outgoing direction in place of inlet class. It fits the first installation. The [additional receipts](README.md) exclude that direction rule. No optimization here identifies the duration of a mark in proper time.
