# Does subtracting the reply wait give one travel time?

**2a and 2b · Bounded Level 202, mask 28.** On the same Z–Y contact
two direct returns differ by exactly one issue unit after removing
Y’s wait. This holds throughout the [proposed clock family](README.md).
The difference disappears if Z starts timing from its last receipt
before sending. The books distinguish these two questions.

## What the two readers can check

Use the [85 books](../INTAKE.md), rotation one, decreasing priority.
Each row lists **operation numbers**, including issues, in order.
At both arrivals the receiver first learns the sender’s latest credit.
The [replay](echo.py) checks these fresh marks against the native
registrations and matches the payments by contact and ordinal.
The marks alone would leave the route ambiguous.

| Caller and responder | Send | Receive | Reply | Return | Caller elapsed | Reply wait | Difference |
|---|---:|---:|---:|---:|---|---|---|
| Z and Y | 6 | 6 | 7 | 7 | p−1 | 1 | p−2 |
| Z and Y | 12 | 13 | 14 | 13 | p−2 | 1 | p−3 |
| U and B | 8 | 10 | 12 | 10 | p−1 | 2 | p−3 |
| U and B | 14 | 16 | 18 | 17 | p+t−1 | 2 | p+t−3 |

Use common issue units. Let i and j be the issue ranks at send and
reply. Let a count subsequent receipts before replying and b count
earlier receipts in the caller’s returning intake. The caller advances
two block steps and b+1 credits. The responder stays in one block.
Subtracting the two local spans cancels both origins and gives

    (p + bt − i) − (at + j) = p − i − j + (b−a)t.

Z sends first and then second in its respective blocks. Counting from
the preceding credit adds i back. Extra issues *after* dispatch have
no separate charge in this difference. U’s second return follows an
additional receipt in its intake. [Switching B’s priority](../RETURNS.md)
moves both U requests one receipt earlier at B. Both waits grow by t,
leaving the contrast t. Switching U leaves this contrast unchanged.
Adding 24 to each operation repeats the checks six times in total for
Z and five for U in each of four priority settings. These are repeated
records of one preparation.

## How much could be flight?

Fixed directional delays from issue to recorded receipt fail within
this family. Each direct round trip would have the same sum. A fixed
flight d with a separate nonnegative recording wait per payment fits
all internal payments of the original panel exactly when

    0 < 2d ≤ p − max(6+2t, 3+3t).

Requiring at least d on every payment replaces p by p−2d in the
[origin inequalities](README.md#which-prices-work) and makes them weak.
The same opposite payments and boundary assignments prove necessity
and sufficiency. At p = 8 and t = 1/3 the largest common d is 2/3.
This split assumes no further restrictions on waiting. Neither d nor
the proposed clock prices are measured by these contrasts.

Run `python3 -IBS echo.py` here with Python 3.11 or later.
