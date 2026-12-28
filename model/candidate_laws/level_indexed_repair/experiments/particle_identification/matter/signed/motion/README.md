# A moving signed count on two routes

In two bounded Level 202 preparations with equal funding, shifting one unit between sources gives opposite signed counts at three successive detectors on each route. At their meeting, station 1228 can still tell which route brought the shortage. Two further detectors agree on the shortage and its incoming door in both preparations. [Plan](PLAN.md) · [Local readings and transfer tickets](readings.json)

## 2a · What the detectors measured

All working stations opened with one resident. Each even station within fourteen contacts of 1228 received three extra units in the full control, for a total of 507. Preparation A withheld one initial unit at 824. Preparation B withheld one at 1012. Each collected its entire 506-unit surplus by clearance, with no further intervention. We used bounded placement 1 with seed 1477 and set the initial ready doors along both routes and their common continuation identically in all three preparations. This enrolls two routes in a locally funded flow. The crossed field experiment follows the same incoming contacts. [Downstream receivers under reversal](../field/README.md)

Each detector counted successful incoming transfers after its preceding payout had emptied its available stock. The first outgoing ticket of the enrolled visit marked the instant for reading that count. All incoming and outgoing tickets in the measured visits matched the neighbors' records. On the first two contacts the observer read its first intake followed by payout, and on the third its second such intake. Each payout emptied the available stock again. The clock column gives each detector's own cumulative number of successful receipts at its first outgoing ticket. Counts and entries are exact.

| Route from source | Detector | Intake A | Intake B | B − A | Receipt clock A / B | First outgoing entry A / B |
|---|---:|---:|---:|---:|---:|---:|
| 824 | 919 | 2 | 3 | +1 | 2 / 3 | 3 / 4 |
| 824 | 1016 | 2 | 3 | +1 | 2 / 3 | 6 / 7 |
| 824 | 1121 | 2 | 3 | +1 | 5 / 6 | 9 / 10 |
| 1012 | 1117 | 3 | 2 | −1 | 3 / 2 | 4 / 3 |
| 1012 | 1224 | 3 | 2 | −1 | 3 / 2 | 7 / 6 |
| 1012 | 1339 | 3 | 2 | −1 | 6 / 5 | 10 / 9 |

In the fully funded control each of these intakes contained three receipts. Thus either actual preparation has one shortage that follows the selected route. The comparison B − A shows where the unit was restored and where it was withheld. Reversing receiver priority reproduces all six signs and the meeting comparison.

## 2b · Which contacts the observers can agree on

At 1228, ordinary-priority A received from 1339 and 1343 while B received from 1121 and 1343. Its next outgoing ticket was entry 12 at credit 5 in both arms. Both paid 1121 and 1339, omitting 1343 on this visit. Stations 1343 and 1230 then each recorded two receipts from identical neighbors in A and B, and three receipts in the full control. The contrast has returned to zero, but each actual run still carries a one-unit shortage relative to full. The junction's earlier books retain the route difference.

The missed transfer supplies no timestamp. On each short visit the two paid doors have matching receiver records. The *next* real issue from that station went through the previously missed door, and its counterparty recorded it in the next intake. The six ticket pairs on each route, including 1228 → 1343 → 1230, verify this correspondence. The next outgoing refill at each intermediate observer came after that observer's incoming refill. For example, both arms have ticket (1228, side 0, ordinal 3) at sender credit 8 and receiver 1343's credit 9. These positive transfers establish the causal comparisons used here. There is no measured elapsed time between the omissions at different stations.

This identifies a mobile deficit of one payable unit in this prepared flow. Comparing two equally funded histories produces opposite relative signs, while comparison with full identifies the surviving deficit in each. The finite result establishes neither electric charge nor the production or annihilation of two particles. The full-sphere extension, duration in a shared geometry, and response to an independent electric field remain open for this measurement.

## Reproduce

Run `python3 -I -B study.py` in this directory to decode the archived station books. Run `python3 -I -B study.py --acquire` to regenerate all six histories on the native kernel and verify their archived bytes and readings. The replay checks counterpart identities and masks, counts, refills, and clearance. [Checker](study.py) · [Bilateral book archive](books.json.gz)
