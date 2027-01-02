# Which of the reversed gaps needs an equal price per payment?

**2a and 2b · 1477 low, placement 533557.** On the [fixed first suppliers](FIXED_SUPPLIERS.md), 4650 and 4433 each separate their first S and T by **one turn of 4025**, in opposite directions. Under the grouping and pilot assumptions below this survives arbitrary positive fixed prices per directed contact, even fitted separately to each loading. At 4652 the same numerical gap needs more calibration. The local order at all three comes straight from their books.

[Freeing the pilot dates](SIDE_ECHO.md#deriving-the-regular-pilot-and-its-common-unit) recovers the period from the round trip through 4224 on each loading, under the same contact and grouping hypotheses. The calculation below can therefore use it.

## Numerical check

Use the same AC and BC, full signed matches and 30 triples of issues at K = 4025. The [reader](supplier_dates.py) replays the [archive](fixed_suppliers.json.bz2) through `fixed_suppliers.py`, including the controls. The unmuted traffic is identical between the two budgets and the distant control within each loading and priority. Both priorities give the following values.

Give K's successive triples dates 0 through 29. Group consecutive receipts with the immediate issues they enable. A first receipt at a vacancy may have blocked earlier, so leave it separate. At K use the next triple after the intake. Treat these as equal dates within each group. First try half a turn from each issue to its matched receipt. This is a witness proposed from earlier traffic. The pilot spacing, grouping and transfer prices are hypotheses. The calculation uses no dates from the execution schedule.

S leaves 4232 for 4029 at posting 5, T leaves 5546 for 5317 at posting 4. These are the second issues, at half-turn indices (37,39) on AC and (41,39) on BC. Tracing a marked route backwards stops at home. S had already been to 4033 and returned. Sum each relay's entire wait from first receipt to the actual forwarding issue on the indicated first-supplier chain, including intervening intakes. In K turns the numerical forecast agrees throughout.

| Listener | S−T received AC, BC | S waits AC, BC | T waits AC, BC | S−T after removing launch difference and differential waits |
|---|---|---|---|---|
| 4650 | −1, +1 | 4, 4 | 3, 3 | −1 |
| 4433 | +1, −1 | 3, 1 | 3, 5 | +2 |
| 4652 | −1, +1 | 5, 4 | 4, 3 | −1 |

At 4433 subtracting only the launch spacing leaves +2 then −2. The T wait at 4646 before sending to 4433 is 1 then 2. Subtracting all waits too leaves half the difference in route lengths, nine payments against five. This last identity follows by telescoping, so it gives no independent evidence for equal prices.

## What the data force conditionally

Allow a separate fixed duration per directed payment, keeping K's spacing and the group dates. In half turns write each duration as one plus an unknown change. Each receipt inherits its matched issue date plus that duration. Each non-K issue inherits its preceding posting's date. This recursion terminates on the checked books. It expresses every date as its witness value plus a linear form in the changes. Equating adjacent dates within each group gives homogeneous equations. A comparison stays fixed when its form reduces to zero against those rows by rational elimination.

* On **each arm alone**, the two gaps at 4650 and 4433 and the 4646 wait just identified reduce to zero, even omitting the extra equality rows at all three listeners. Their forwarding rules and matched contacts still enter the recursion. This uses later books and is a retrospective check.
* With the **same directed prices across arms**, every BC minus AC change in the table's raw gaps and total waits is forced, as is the +2 change in source spacing. The S waits to 4433 are individually forced too.
* The individual source spacings, gaps at 4652 and remaining total waits have nonzero remainders even pooling both priorities and retaining every local tie in the witness. Each such form changes along some vector in the joint nullspace. Take a sufficiently small multiple to preserve positive prices and all finitely many strict local orders. This supplies alternative clocks within the stated model.

Thus the reversal is consistent with changing waits on fixed contacts. The evidence does not select this response over other treatments of handling, establish equal physical pilot periods, or convert the gaps into geometric range.
