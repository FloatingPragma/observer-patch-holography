# How often do two arrivals meet again?

**2a and 2b.** Search the completed ordinary settlements for
all pairs of terminal collections. This survey found repeat
meetings. It used the ends of the books to select the records.
The [live test](README.md) removes that selection.

This is level-indexed repair v0.1. The final law remains open.
[Plan](MEETINGS_PLAN.md) · [First group](earlier.json.gz) ·
[Held group](later.json.gz) · [Extraction](windows.py) ·
[Forecast and replay](meetings.py)

## 1 · Which pairs enter

In each observer book read the order of issues and receipts.
Join each working issue to its matching receipt on the same
directed contact by ordinal. Check the payload too. A terminal
contact can be removed when it is last at both ends. An issue
to a collector need only be last at its payer.

These joined events have no order cycle. For an existence proof,
within each half-service list the payers in receiving priority
order and each payer's issues in their own order. A sender uses
each door at most once and every receiver uses the same ordering
of sender addresses. This list respects all the local orders.
The comparison itself uses only the books and the contact map.

At settlement a terminal event must be a collection. If it were
a working payment, the recipient would still have a payable
unit. Choose a terminal collection. Remove it, then every
terminal working contact possible before another collection.
Each newly removable contact touches an endpoint just exposed.
Try every exposed collector payment as the second loss and
repeat the removal of working contacts.

Removing an available working contact cannot obstruct any other
terminal collection. Conversely every admissible nonempty suffix
has a terminal element. This enumerates every possible choice
of two losses. For fixed losses the largest suffix is unique,
since the union of two admissible suffixes is admissible.
An ordered pair of losses at the same station uses its last two
collection issues. Distinct orders of removal that give the same
choice must give identical local suffixes. The archive stores the
union of the suffixes and the local credits and doors just before
that union. Native replay checks the selection from the full books.

## 2a · Score the next meeting

Check the [two-door reconstruction](DOORS.md) on every suffix.
Only count a meeting when two consecutive receipts are in the
suffix. Remove matching contacts from the front until reaching
such a second receipt. At that cut both units must be at the
receiver. A pair of incoming credits cannot be followed by a
third without an intervening payment. Start the prediction
from the doors and credit readings at this point, withholding
the actual later contacts and terminal collectors.

| Levels 0, 1, 2 combined | Seeds 2801–2812 | Seeds 2813–2824 |
| --- | ---: | ---: |
| Complete settlements | 36 | 36 |
| Candidate pairs of losses | 309 | 376 |
| Suffixes with a meeting | 16 | 14 |
| Suffixes with a further meeting | 3 | 1 |
| Further meetings | 5 | 1 |
| Subsequent slots predicted correctly | 22,478 | 11,334 |
| Private copies agree on the first reunion or its absence | 11 | 9 |

The held group reversed the receiving priority and traversal.
The counts include every pair on each opening. The suffixes can
overlap. The control lets the two arms turn their own copies of
the original doors after the split. It predicts the wrong first
reunion on two of the four positive cases and eight reunions that
do not occur. The shared doors predicted every subsequent slot.

On Level 2 seed 2815, receiver 125 at credit 2701 is the first
meeting in the suffix ending with collection issues at 275 and
277. Both arms then made 344 transfers to 433. Its second
credit in the pair is 2427. Payers 392 and 438 confirm the two
receipts. Private copies instead give 460 after 61 transfers.
The later live replay of this known example starts earlier with
units at 319 and 531. It predicts the arrival at 125 too.
That replay is excluded from the fresh sample.
