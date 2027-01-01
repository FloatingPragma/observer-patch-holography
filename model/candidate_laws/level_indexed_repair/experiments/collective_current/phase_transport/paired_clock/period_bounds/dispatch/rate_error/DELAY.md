# Can a message wait even when it arrives alone?

**2a and 2b · Free returns on bounded Level 202.** Q records a payment
from C between two issues. No other receipt sits ahead of it in that
intake. Could the whole delay be travel? Two paths give a bound
if observers use a common mean step and date every receipt within
5/7 of a step of its nominal date. With [minimum gaps and deliveries](PLAN.md#when-must-a-single-arrival-wait)
of 1/7 each the delay must rise by at least **2/7 of a step**.
Halving the minimum gap permits equal delays.

## Which records give the bound?

Use native priority. X, H, C and Q here are (−5,−3), (−5,−4),
(−4,−4) and (−3,−3). The table counts **operations** from one.
Each path lists four receipts. On the outward path go forward three
operations at each of the first three stations to find the issue
that pays the next one. On the return path go forward two, two and
one respectively. These are two separate paths in one preparation.

| Opening | Outward X H C Q | Return Q C H X | Extra payment C to Q | Internal payments |
|---|---|---|---|---:|
| 19 | 15 17 19 19 | 200 202 202 199 | 203 to 203 | 11,900 |
| 25 | 11 12 13 13 | 194 196 197 195 | 197 to 197 | 11,898 |
| 22 | 3 5 7 8 | 207 208 208 205 | 209 to 210 | 11,902 |
| 28 | 5 6 7 8 | 207 208 209 207 | 209 to 210 | 11,900 |

We found the comparison on 19 and 25. The [reserved tests](PLAN.md)
on 22 and 28 used longer books than the earlier prefixes. The extra
payment was among the deliveries required to pass the delay test.
Neither its position nor the path indices were specified in advance.

Write D for the delay from C’s outward issue to Q’s receipt, and D′
for that of the extra payment. C issues the latter one operation
before forwarding to H. Let Xspan run from X’s first listed receipt
to its last. Let Qspan run from Q’s outward receipt to its receipt
of the extra payment. On mask 19 these count 91 and 92 receipt gaps.
In every row Qspan counts one more gap than Xspan.

From X’s start, follow the outward path, advance by Qspan, step
**backwards** by D′ to C’s extra issue, and continue to X by H.
The dates at each junction cancel. In any one additive comparison,

    D′ − D = Qspan − Xspan + S + F.

S adds the nine outward local gaps, one gap at C and one at H.
F adds the four delays on X to H to C and C to H to X. No
synchronization enters. A fixed flight time on C to Q cancels even
if all other directions have different durations. In that account
D′ − D is the assigned change in waiting. Variable travel could also
contribute. The books give the order. With positive additive durations
the identity already implies that if D′ ≤ D, X’s 91 gaps on mask 19
take longer than Q’s 92. Neither reader directly measures a wait.

## Exact range test

Normalize the common mean step to one. Give each local gap at least
a, each delivery at least d, and require receipt dates within J of
the reader’s own straight line through credit 159. Each origin is
free. Thus Qspan − Xspan is at least 1 − 4J and

    D′ − D ≥ 1 − 4J + 11a + 4d.

Two paths also constrain J. H counts **two more** gaps than X.
Use the first payment out and the last one back to get the first
inequality. The full paths between X and Q give the second, since
the two listed Q receipts span the same count as X.

    4J ≥ 2 + 4a + 2d,      4J ≥ 14a + 6d.

The bounds meet at 5a + 2d = 1. For 0 < d ≤ 2a along this line,
the smallest J is (7a + 3d)/2 and the least increase D′ − D
there is **2a**. The [integer construction](delay.py) gives dates
at both ends of the segment with D = d and D′ = d + 2a. The end at
zero is a weak limit. Interpolation preserves every inequality and
gives positive delays inside. Each solution checks every local step,
every matched internal payment and all 85 readers’ date bounds.
The proof concerns these books, with no extra paths imposed outside.

* At a = d = 1/7, J = 5/7, **all** six delays on the two paths
  equal 1/7. The second inequality is tight. Q’s extra delivery
  takes at least 3/7. With a constant flight this forces at least
  2/7 of waiting even though Q records no competing receipt.
* Keep d and J and halve a. A second construction gives **every**
  delivery duration 1/7 with zero waiting on the very same books.
  These two calibrations predict the same recorded payer order.

### How much of the delay can the clock remove?

Keep d = 1/7, J = 5/7 and one flight of 1/7 per contact. Allow
each local gap to have its own length above or at the common floor a.
Consider only the **first receipt in each intake**, where no recorded
arrival precedes it in that group. Across the four panels there are
30,887 such internal payments. Later receipts may wait arbitrarily.

For 0 < a ≤ 1/7 the smallest possible maximum wait at these first
receipts is exactly

    max(0, 11a − 9/7).

The lower bound follows from D′ − D, since the extra payment arrives
alone. At a = 9/77 a single assignment per panel lets every first
receipt have zero wait. At a = 1/7 all their waits fit within 2/7.
The checker constructs both assignments in units of 1/77. Interpolate
between them or reuse the first assignment for smaller a. Thus an
independent lower bound above **9/77** would force waiting under this
choice of step, flight and tolerance. The records supply no such
calibration. Counting a later receipt behind an earlier one cannot
settle this comparison.

### Do paths through other neighbours change the threshold?

The threshold survives on both bounded widths. Some dates that work
on the 85 books fail once a payment can leave the sample and come
back. The [full check](excursions.py) adds those path constraints and
verifies new dates against every local gap and every transfer through
the cut. Each opening at width 54 has 982,958 operations and 490,658
payments between readers. Width 58 with reverse enumeration has
1,136,377 operations and 567,249 such payments.

Both endpoint constructions at 9/77 and 1/7 extend, so the same
interpolation works. At 1/14 the construction with zero waiting on
all internal payments also extends. Outside the sample the same
gap and delivery floors apply. The date tolerance and upper bounds
on waiting apply only inside. Each replay continues to settlement
to check the fingerprint. Later operations cannot precede the cut
on any payment path.

Run `python3 -IB excursions.py` and `python3 -IB excursions.py --wide`
with NumPy and the settlement compiler available.

## An energy test without a local gap floor

Suppose X, H and C each use a [closed predictor](../../../three_axes/contacts/SPEED.md)
with certain answers for the direction and door, on one time scale.
Let e bound each mean energy above its lower limit in units of Planck’s
constant divided by one mean step. Each outward span has four distinct
answers. Each of the two remaining local gaps in S has different
answers at its ends. Thus S ≥ (3 × 9/8 + 2 × 1/4)/e = 31/(8e).
Even with arbitrary local spacing, **an unchanged C to Q delay** at
d = 1/7 and J = 5/7 would require e ≥ 217/72. This is a necessary
energy budget. No independent measurement here establishes that
budget or isolates a reader from its neighbours.

## A second observer check

At (5,4) the [three predicted issues](PLAN.md) 275, 281 and 287
gave replies at 280, 286 and 292 on both further openings. These
are three repeated replies. The four participating readers have
identical operation lists across all four openings. Both directions
have single arrivals. The caller reads the same six
codes each time. At (4,3) the request through reply reads 51432,
51432 and 5142. The payment from (3,3) comes after the third reply.
Hence a positive price per completed code gives a shorter third
turnaround by the price of code 3 while the caller’s interval stays
fixed. The sum of the two delivery delays must rise by that price.
This local implication assumes those prices. The full timing test
above needs no price per code.

Run `python3 -IBS delay.py` and `python3 -IBS singleton.py` here.
Run `python3 -IB extend.py` to settle both widths again. Each
observer’s date bounds start on its own book. The cut at 216
services only selects how much to retain.
