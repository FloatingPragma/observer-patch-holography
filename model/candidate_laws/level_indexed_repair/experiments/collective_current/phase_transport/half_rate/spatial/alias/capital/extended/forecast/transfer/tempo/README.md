# One grant advances the same two tickets by half a period

**2a and 2b · OW-03 and OW-30.** On the [three copies](../README.md), B pays C and C pays the reader U. At **128 of 256** funded comparisons the same two directed ticket numbers arrive earlier. The other 128 already arrive early. When C pays early, U pays C back before its next primary mark. Under a clock calibration using other payments, C gets this return **three quarters of a period** after U’s starting mark. The timing proof omits all new issues from the funded station.

[Reader](read.py) · [Native replies](../responses.json.gz) · [Free calendars](../../../../../dates/README.md)

## What the books say

Use the first and last appointments on each mounting, both scans and the 16 preparations with no left launch. Two readers on each of 384 copies give 768 comparisons. Match the same link and ordinal across **separate** copies. U is 65180 or 64128 on bounded Level 202, 2034 or 2018 on complete Level 5.

Set U’s starting primary intake to zero in each trial. Define $q$ as half the gap between the first two intakes of the left reader on the blank. U’s next primary mark comes at $T=4q$. The dates below include handling. Each mounting has its own unit.

| Corrected date | Earlier payment, 512 comparisons | Later payment, 256 comparisons |
|---|---|---|
| 0 | B’s intake before issuing to C | Starting primary mark |
| $q$ | C receives from B | |
| $2q$ | U receives from C and its intervening payer | U hears the intervening payer alone. B records the intake before issuing to C |
| $3q$ | C receives U’s reply | C receives from B |
| $4q$ | U hears the primary payer alone | U hears C and the primary payer |

Funding the other arm preserves the two intake groups in every comparison. The change from late to early advances both arrivals by $2q$. The dates refer to intakes. The grant has no independent clock entry.

## Why the changed replies can be timed

Calibrate each mounting separately on the first 80 intakes of the 52 blank books in scan zero. On Level 202 there are 5,196 matched transfers, on Level 5 there are 4,646. Use the [same station offsets](../../../../../dates/README.md) and one date per intake. In the blank, a payment from $x$ to $y$ takes a handling time set by the sender and payer group, plus a directed flight $f_{xy}$. Compare elapsed sums by exact elimination. Read only through the two subsequent marks on the trial copies.

* For a single passage, use the blank duration only if the sender’s entire book through its issue burst matches its untouched copy and the blank equations force a corrected duration of $q$. This connects all six tested dates in **536 of 768** comparisons.
* For two payments issued together, the handling delay cancels. Compare the destination dates only if the blank forces $f_{xy}-b_y=f_{xz}-b_z$ for station offsets $b$. Assume this flight difference transfers and the issues share a departure, even after a change in the sender’s records. Adding these ties connects all six dates in **768 of 768**. Both tests exclude all post-stop issues by the grant recipient, even for ties. Other observers’ books can be compared afterwards.

**A necessary check.** Even allowing single passages at changed senders whenever their payer set is calibrated leaves 64 final marks undated by that search. At 65157 on Level 202 and 2045 on Level 5 a three-payer intake has no blank handling signature. The worker sends to U and to 64130 or 2020 respectively. That neighbour’s receipt is independently dated at $4q$, so the same-burst comparison fixes U’s receipt. Drop the shared departure or stable flight difference and allow a separate delay on that last delivery to U. U has only that payer and no later issue in these books. Its final date can move later without breaking any recorded order.

The comparison assumes one date per intake and unchanged passage times across resumption for the selected senders. It gives no duration for a separate laboratory pause, isolated flight or physical second. Run `python3 -IBS read.py` here.
