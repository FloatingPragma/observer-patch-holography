# Predicting the return from the resting bill

**2a and 2b · OW-02/03.** The [plan](../RIM_PLAN.md) fixed the return forecast before the changed releases. Each starts from opening 54 on the first bounded Level 202 mounting, ordinary priority. Put three extra units at one of the 30 rim stations on each of four preparations. The extra funding enters once at release.

[Clock and route replay](timing.py) · [Free books](runs.json.gz) · [Joint check](read.py) · [Original timing comparison](../TIMING.md)

## Which intake will U record?

The [resting tests](../second.json.gz) precede the extra funding. On separate copies, try one or two grants each at A and B. Require exactly one paid issue from each to its designated receiver, confirmed by both receipts. The forecast uses only the resulting bill. The reader first locks all four answers, before opening the rim books.

| Prepared | Resting bill | Saving | Predicted intake at U |
|---|---:|---:|---:|
| Neither | 4 | 0 | 17 |
| A | 3 | 1 | 15 |
| B | 3 | 1 | 15 |
| Both | 2 | 2 | 16 |

The mapping from saving to intake came from the earlier trials. This tests whether it survives a change of the release. A successful forecast alone establishes no energy conversion.

## What the other books can check

U (65180) numbers intakes in its free book, grouping receipts before its next issues. Following the cut, each directed contact is numbered afresh at both ends. There is no shared start date. At intake 11, U receives its sixth payment from P. Take U's next issue to C. At each subsequent relay follow its next issue to the station specified in the plan. The path is U → C → X → H → X → C → U, with C = 65183, X = 65176 and H = 65165.

For this separate check, hide U's book after departure. Use the other 30 books through intake 42 to identify the final C → U ticket and price the path. Its receipt at U must be absent from the supplied prefix. Some of the other records can be later than that receipt.

The earlier [six steady controls](../../portable/timing/README.md) are the only calibration data. Assume a date for each intake, a repeatable handling duration for each sender and payer set, and a flight duration for each directed contact. Check that the six passages sum to three clock intervals. If a relay waits from intake $j$ to $k$ before issuing, check that wait separately against $(k-j)$ intervals using signed paths. These paths use no U entry from intake 11 onward. Add three plus all such skips to U's departure intake.

Finally reveal U's book. Match the terminal ticket and its actual intake. Require all 21 successive returns at U through P (65157) or S (65171) to have the same calibrated duration, and verify that positive times fit the matched receipts. A missing return, missing certificate or wrong intake counts as a failure.

## Where the prediction missed

The unchanged clock gives **2,520 of 2,520** equal gaps. The route calculation using relay records identifies the observed intake on **120 of 120** releases. The saving alone predicts **115 of 120**. These counts cover 30 changes on one selected apparatus.

| Prepared | Right on first prediction | Missed rim sites | Predicted → observed |
|---|---:|---|---|
| Neither | 27/30 | 64844, 65238, 65256 | 17 → 15 |
| A | 29/30 | 63134 | 15 → 16 |
| B | 29/30 | 63134 | 15 → 16 |
| Both | 30/30 | None | |

Thus a price known at rest can leave the return date ambiguous even when the measured intervals agree exactly. The five misses remain failures of the price forecast. A check using later records cannot recover that forecast.

A retrospective control compares each route with the corresponding unperturbed release. Record the departure intake, each relay's intake on receipt and issue, the ordinal on each directed contact and the payer set before each issue. Omit U's return intake. In **19** releases this comparison changes. The saving still predicts the date on **14** of those. This is a separate comparison from the [24 current readers](read.py), who need different records.

Run `python3 -IBS timing.py` here. It reports the four readings for each miss and compares the routes. Run `python3 -IBS read.py` for the joint result with the exterior balance and current measurements. Neither comparison independently identifies an electron, a physical second or an action unit.
