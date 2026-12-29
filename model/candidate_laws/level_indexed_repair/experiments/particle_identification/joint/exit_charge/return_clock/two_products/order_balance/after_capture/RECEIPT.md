# A reference catcher can report when the pairing is ambiguous

**The first receipt at 33363974 can separate the two clean routes
and flag a mixed arrival.** The instrument uses the existing receipt
clock of 33363969 and one ordinary source bit placed at relay 33358336.
Without that bit, two observers can make the same distinction together.
The payments agree with the [original experiment](README.md) at every
cut. These are additional readings of level-indexed repair v0.1.
An independent rest-energy measurement on the reference law remains open.

## 2a · One observer

First establish the direct capture at 32674310. In these preparations
B always launches. Which reference does its other payment fund?
Call the high-work reference at position 8 H and the low one at 7 L.
H receives exactly once from junction 2. That junction first pays H
and on a second issue pays toward L. The budgets and guide doors are
fixed by the [experiment](RECEIPT_PLAN.md).

Install 2 and H as the two clock readers. H records the latest
delivered credit of 2. Mark relay 1 with one bit of the ordinary
five-bit payload. It lies upstream on B's guide. Neither emitter
gets a label. The bit spreads by union. It says that a report
arrived along that route. It cannot say which unit paid for an issue.

| H's only receipt | Credit of 2 | What H can conclude |
|---|---:|---|
| Bit absent | 1 | Only A reached 2 before this payment. B funds L. |
| Bit present | 1 | Only B reached 2 before this payment. B funds H. |
| Bit present | 2 | Both reached 2 before either issue. Either assignment fits. |

This table follows from the contacts. With one receipt above the
resident holding, 2 has exactly one surplus. With two receipts it can
pay twice, and both payments carry the bit. A different receiving
priority reverses the order of the two arrivals in the mixed case.
Neither order resolves who funded which exit. B alone and B followed
by a late A remain indistinguishable to H. Both fund H on this menu.

Moving the bit to 2 makes it appear on all three reports. Moving it
to A reverses the clean readings. Placing it at 0, 4 or 5 gives the
same table as 1. This is a declared instrument setting.

## 2b · Compare two unmarked records

Instead install position 0 and H as the clock readers. Let H read
the carried credit of 0. Ask 2 how many receipts it had when it
first paid H. It can count them in its own book without a reader slot.
It need not report their order.

| Outcome | Credit of 0 at H | Receipts at 2 before paying H |
|---|---:|---:|
| B funds L | 0 | 1 |
| B funds H | 1 | 1 |
| Unresolved | 1 | 2 |

The two reports come from the **same run**. B's guide passes through
0 before reaching 2. Even if 0 has already received a payment, its
mark has to reach H to count. The first column by itself mistakes a
meeting for a clean arrival. The second alone misses the clean split.

With a fixed receiving priority H gets exactly the same unmarked
door byte in all three cases. Its six possible opposite-lane peers
among these twelve stations are 0, 2, 4, 7, 9 and 11. The first
two give the respective columns. The others always give zero.
So one unmarked peer stamp cannot distinguish all three results on
this menu. One well-placed bit suffices in addition to the stamp.
This bound concerns the one receipt and the specified peers only.

## Scope and replay

On the complete Level 1 sphere the corresponding positions 0, 1, 2,
H and B's direct catcher are 0, 7, 2, 41 and 11. On the bounded
Level 202 chart they are 32670721, 33358336, 33363969, 33363974
and 32674310. The two methods each passed 16 comparisons
across the four forks, two priorities and both mountings. In four
of the 16 the required answer was unresolved. The six unmarked
peers and six single-bit placements give 192 comparisons in all.
Level 202 collars three and six reproduce the same words.

The [native replay](stamp_run.py) reindexes whole homes for the two
clock slots, preserves the lanes and clears dormant chart labels.
The [reader](stamps.py) removes the one bit and compares each contact
with the original, then checks the propagation of the bit and clock
from the paired books against the delivered record. Run
`python -IBS stamps.py` for the [archive](stamps.json.gz) or
`python -IB stamp_run.py` with NumPy and a C compiler for reacquisition.
The detector prices belong to the unmarked original. Neither a clock
rate nor an incident momentum is assigned by this routing test.
