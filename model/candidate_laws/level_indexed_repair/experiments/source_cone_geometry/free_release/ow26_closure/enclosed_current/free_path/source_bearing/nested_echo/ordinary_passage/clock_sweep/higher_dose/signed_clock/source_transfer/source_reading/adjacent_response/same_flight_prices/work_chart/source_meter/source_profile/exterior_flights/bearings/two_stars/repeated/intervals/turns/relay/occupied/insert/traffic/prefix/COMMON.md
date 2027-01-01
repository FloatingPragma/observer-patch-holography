# One timing rule for every arrival at three observers

**2a and 2b · Same q97 sources, both arms and all paid forks.**
Observer 33 can date a receipt as soon as it arrives. Count
the completed triples of issues since a local reference and
the receipts since the last issue, including the new receipt.
The rule below agrees on every [shared prefix](README.md).
It also permits an exact comparison of two travel hypotheses.

**With the same spacing inside an intake at 7 and 33, the
six contacts require unequal travel.** Allow two different
spacings and equal travel fits. Even in the common calibration
two different travel durations fit with exactly the same dates
on every receipt through clearance, including at other observers.
What differs is when 16 and 33 dispatch their payments.

## Which condition makes unequal travel necessary?

Use the [three comparisons](../FLIGHT.md#three-comparisons)
on the original four histories. Within each book let the first
receipt of each intake have a fixed recurrence period. The
periods and origins at 7 and 33 may differ. At 7 let a be the
duration from the second to third receipt and at 33 let b be
the duration from the first to second. Use constant positive
values on these marks. Write Cⱼ for the date of 33's **first**
receipt minus that of 7's **second**. This difference is
affine in j when the second receipt at 7 also has a fixed
phase in its intake.

At j = 8 and 60 observer 16 pays 33 before paying 7. Thus

    C₈ < D,     C₆₀ < D,     D = d(16,33) − d(16,7).

At 33 the second arrival of intake j = 33 is from 52. The
path through 18 and 35 starts at 7's third arrival and ends at
this second arrival. Therefore

    C₃₃ + b − a > P,     P = d(52,33) − d(52,35) + d(18,35) − d(18,7).

Since 52 C₃₃ = 27 C₈ + 25 C₆₀, **D − P > a − b** for stable
durations per directed contact. The two clocks' origins cancel.
Equal travel requires b > a. One common separation for these
pairs of receipts rules it out. The same-price assumption is
a testable calibration premise. The earlier [transfer result](../TRANSFER.md)
constrains the price of completed triples and leaves this
internal timing open.

## Two choices of spacing

All numbers in the table are comparison units. Add 12j to the
listed dates. Use only the first k entries on an intake of k
receipts. A second receipt always takes the second entry,
whichever neighbour paid. The first entry is fixed even when
a later receipt follows. The rule never has to know k in advance.

| Observer | Common spacing | Different spacings | Local range of j |
|---|---|---|---|
| 16 | −2, −1, 0 | −2, −1, 0 | 0 through 86 |
| 7 | 3, 4, 5 | 3½, 4, 4½ | −1 through 71 |
| 33 | 4½, 5½, 6½ | 3½, 5, 6½ | 0 through 85 |

The earlier direct matches identify the starting groups.
Each subsequent group follows another three local issues.
For instance the first two receipts at 33 in intake 33 are
135 and 136 on its own clock. On the paid fork the additional
receipt 137 at 33 gets the third date. The first two dates
stay fixed. The recurrence period, origins and spacings in this
table are supplied examples. No common clock is introduced.

## A sharp range even with all the receipt dates held fixed

Choose a travel duration of two on every contact except 16 ↔ 33.
Call the shared duration in both directions there f. Let s be
the first phase at 33. Observer 16 receives its last payment
at 12j, sends to 33, then sends to 7. The latter arrives at
12j + 4, so it left at 12j + 2. The payment to 33 leaves at
12j + s − f, strictly between those dates. Thus

| Reading convention | Necessary and sufficient | Two examples sharing every receipt date |
|---|---|---|
| Common spacing | 2½ < f < 4½ | 3 and 4 |
| Different spacings | 1½ < f < 3½ | 2 and 3 |

The [replay](common.py) establishes sufficiency on every listed
history. Keep a variable R for the receipt date of each matched
payment. A send has date R minus its flight. For a payment to
a collector this is just an auxiliary variable for the send.
Consecutive entries in a book give a strict lower bound on the
next R from the preceding R. Each bound is affine in f. Impose
the larger of its values at the two proposed f values, then
propagate all bounds in topological order. At a fixed receipt
check the proposed date against all incoming bounds. Check every
inequality again at both endpoints using integer arithmetic.

Each strict pair in the table passes with **one list of receipt
dates per history**. The two limiting endpoints pass together
when ties are allowed. Interpolation with positive weight on
the strict pair covers any closed subinterval of the stated
open range. The other observers' dates are free to differ across
different preparations. The rule in the first table is unchanged
across preparations on its stated windows.

For the common example with f = 3 or 4, the issue to 33 is
respectively 1½ or ½ units after the last receipt at 16.
The next issue to 7 is at 2 in either case. A calibrated
local measurement of when the first of those two issues occurs
could distinguish these examples. Another receipt date alone
cannot. This is a constraint on additional instruments for
ranging. It supplies no conversion to metres and no gravitational
source or force law.

Run `python3 -IBS common.py` here after [checking the records](README.md#replay).

The [fourth observer](FOURTH.md) measures a reversal that prevents
this calibration from transferring unchanged to the rest of the route.
