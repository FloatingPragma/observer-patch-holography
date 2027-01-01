# Can two clocks predict a later signal and a purchase limit?

**2a and 2b · Bounded Level 202, seed 1486.** The [same switch](SWITCH.md) gives a two-turn or four-turn rhythm to one sponsor. We used both sponsors' clocks to predict a later return pattern, the arrival of news from the other sponsor and the change in the number of payments each could afford. **All 256 longer tests passed on both clocks. The purchase difference is the same for both rhythms.**

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=notice-limit) · [Signed books, marks and purchases](limit.json.gz) · [Acquisition and reader](limit.py)

## A longer wait

Keep the 32 settings with direct or relayed one-unit preparation. Use both intake priorities, both funding choices and two switches or hold then switch. The first pulse reaches the far relay at its own receipt 195. Restore at the near relay on its receipt 237. The later pulse moves from receipt 291 to **315** at the far relay. Keep both sponsors' initial grants at 900 and follow each for 240 turns of three issues.

On the original trials, each sponsor's receipt numbers 69–73 and 101–105 gave the same five turn numbers shifted by 63. To measure the arrival of news, each sponsor finds the first receipt carrying a report of at least the other sponsor's receipt 70. Repeat for 102. The two notices were 32 receipts and 63 turns apart.

The [four-turn repeat](FRESH.md#why-the-delay-can-change) suggests that another 24 receipts at the relay add 16 sponsor turns and eight receipts. Its earlier proof was for a different point in the procedure. We used this as a forecast here. Before running the longer trials we fixed these tests.

| Comparison on each sponsor's own clock | Prediction | Result |
|---|---|---|
| Turn numbers at receipts 109–113 relative to 69–73 | Add 79 to each | 512 of 512 |
| First report of the peer reaching 110 relative to reaching 70 | Add 40 receipts and 79 turns | 512 of 512 |
| Additional payments affordable just after receipt 110 relative to 70 | Subtract 197 | 512 of 512 |

A report can skip over the target number. The comparison times the **first news of reaching the threshold**. These clocks have no shared zero. This predicts when news arrives in the receiver's book. The [arrival-order comparison](CROSSED.md) shows why a unique flight duration cannot be inferred.

## What the purchases measure

Over 79 turns a sponsor pays 237 units and collects 40. With no further grant to it the difference is 197. To check this prediction independently of the tally, stop a separate copy on each of the two receipts. Allow only this sponsor to issue, one payment at a time, under the [mounted service](https://github.com/FloatingPragma/observer-patch-holography/blob/ce35abae7603f2c4e9e65bbb315146ac40190f64/model/candidate_laws/level_indexed_repair/service.c#L136). Count the successful issues up to the first refusal. The continuing history is untouched. The archive contains all four purchase lists per trial.

In the [example](SWITCH.md#a-trial-with-no-change-of-starting-doors) with two switches, 40 reads these numbers.

| Initial grant | Turns at receipts 69–73 | Turns at receipts 109–113 | Payments affordable at 70 and 110 |
|---|---|---|---|
| To 3 | 135, 137, 139, 141, 143 | 214, 216, 218, 220, 222 | 559 and 362 |
| To 10 | 135, 136, 139, 140, 143 | 214, 215, 218, 219, 222 | 562 and 365 |

In both trials 19 can buy 556 then 359 payments. It first hears of 40 reaching 70 on its own receipt 72 or 71, respectively, and of 110 on receipt 112 or 111.

This is a common prediction in turns, receipts and paid work. The purchase is a direct capacity test governed by the same conservation law. Applying a single conversion factor to the **difference** cannot give an energy proportional to two different fundamental frequencies. An independently measured excitation energy and the relation of the turn to proper time remain open.

Run `python3 -IBS limit.py` here. With simulator dependencies `python3 -IB limit.py --native` repeats the histories and 1,024 stopped purchases in both traversals.
