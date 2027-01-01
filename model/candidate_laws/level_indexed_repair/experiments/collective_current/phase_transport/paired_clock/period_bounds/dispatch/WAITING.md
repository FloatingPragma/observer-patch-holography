# Can a local phase observation date the ninth dispatch?

**2a and 2b · Bounded Level 202.** A clock hand can reach the same position
after an extra turn. A timing test needs records of where the message went.
On the [four trials](../README.md), B’s last issue before receipt 28 on
mask 28 has an exact range of possible waits. If every internal flight
takes d = P/120, this issue must precede **40%** of the way through B’s gap.
At d = P/200 both **3% and 51%** are possible. Neither value of d is measured.

## A prediction for B, U and A

Let W be B’s wait after its receipt 27 before its operation 54, the ninth
payment to U. As in the [all-contact comparison](ALL_CONTACTS.md), let B
have equal gaps of length P/12 and A repeat three gaps taking P/4.
Use Y and Z for the readers at offsets (−1,−1) and (−2,−1) in the trial.
An arrow joins an issue after the indicated local credit to its matched
receipt. Compare these six payments on mask 28.

    A24 → Y24 → Z23 < Z24 → B25 < B27
    B27 + W → U25 < U26 → V25 < V26 → A27

B’s elapsed time from 25 to 27 is P/6. A’s from 24 to 27 is P/4. Subtract.
**W plus the six flights is strictly less than P/12.** Every intervening
wait is positive. This upper bound only needs the two stated intervals.
If the six flights average at least P/144, the last issue must be early.
The inequality works even with different times in the two directions.

Now give every internal payment the same duration d. For each of the four
allowed A patterns, the full sharp range at every admissible d is

    0 < W < P/12 − 6d.

The [integer replay](waiting.py) keeps all 8,436 payments and both sets of
reports. It constructs weak dates at the corners of this region, including
the tighter d limit for two patterns, and strict dates in its interior.
Each interior point is a mixture of the corners with some positive
weight on the strict point. All constraints are linear in the dates and
durations. This proves sufficiency. It also checks both placements at P/200.

## What can change between successive dispatches?

Compare B’s operations 6, 30 and 54 on mask 28. Each is the third issue
after B’s receipts 3, 15 and 27 respectively. They reach U at 1, 13 and 25.
If each book repeats its own twelve gaps, the sums of wait and flight on
these three payments form an arithmetic progression. Two periods may differ.
Take second differences to cancel both periods and every origin.

If the waits are 3%, 3% and 51% of the same local gap, the flights have
second difference −48% of that gap. Their maximum minus minimum must be at
least 24% of the gap. Equal flight rules out that isolated extra turn.
With equal periods and equal flight all three waits move together. The
two P/200 examples change all three waits together. They allow other
events to move and constrain no other pointer readings.

## When would a proposed pointer fail a second test?

On mask 19 compare B’s wait w₃ from receipt 3 to operation 5 (first issue)
with its wait w₉ from receipt 9 to operation 18 (third issue). Suppose
A and B agree on the length of their respective intervals from 3 to 9.
All four proposed spacings have this property. The records give

    A3 → Y4 → Z2 < Z4 ← B3 + w₃
    B9 + w₉ → U8 < U9 → V8 < V9 → A9.

Subtract the equal intervals. The wait difference w₃ − w₉ must exceed the
sum of the five forward flights less the single B to Z flight. For equal
flights **w₃ − w₉ > 4d**. In particular, placing the first issue at 1%
and the third at 3% would require the B to Z flight to exceed the sum
of the other five by more than 2% of a B gap. A schedule based on rank
alone can fit order with unrestricted delays. It fails this additional
comparison under equal flights. An independent flight or waiting measurement
is needed to decide which description the readers should use.

Run `python -IBS waiting.py` here. The intervals belong to the named
readers. The comparison introduces no clock outside their records.

[Testing both phase schedules](OFFSETS.md) gives a local gap bound at U
and an energy test that allow different durations on different contacts.
