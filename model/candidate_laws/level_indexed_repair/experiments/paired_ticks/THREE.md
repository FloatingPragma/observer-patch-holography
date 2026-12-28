# A sharp three-payment clock test

**Level-indexed repair v0.1 · 1 and 2b.** Two stations and three
payments suffice. The native count ratio below is at most 12 and a
whole Level 0 settlement followed by one release attains it. What
the clocks measure physically remains open.

## What the two observers compare

Identify payments A to B, B to A, A to B by sender, door and ordinal.
At each issue read the last credit on the sending station's book.
At each intake use the credit for that receipt. The two rows of
numbers must each be strictly increasing and start at a positive
credit. Extra payments between the three are allowed.

| Preparation | A and its credits | B and its credits | Payment ordinals | R |
|---|---|---|---|---:|
| Seed 1615, cold | 2 at 5, 6, 9 | 1 at 3, 6, 7 | 2, 2, 3 | 9 |
| Seed 1519, continued | 0 at 34, 35, 38 | 3 at 33, 37, 38 | 12, 12, 14 | 12 |

Write x,z for the two successive credit differences at A and y,w
for those at B. Define R = (y/x)(z/w). In the second experiment B
completes four ticks inside one at A. Then A completes three inside
one at B. The [native replay](returns.py) matches the ticket and
payload at each end. Use whole Level 0, stock two, placement one and
ordinary priorities. For 1519 retain the cleared bank. Give four
units to 0, two each to 6 and 18 and one each to 12, 15, 22, 31 and
36 together. Station 0's credit 34 precedes this grant. Include any
wait across that cut in its next period.

These are selected examples. We designed the second grant to attain
the upper bound. The proposal used the ready doors inferred from the
last payments to arrange consecutive batches. Only the complete native
continuation supplies the reading.

## 2b · Consequence for elapsed times

Assume positive proper periods, timelike local progression from a
credit to a later issue, and causal delivery. The first interval at A
contains the first at B along a causal curve. Follow A to its issue,
the payment to B, B through its return issue and the return to A.
Similarly the second interval at B contains the second at A.

Let H at each station bound its longest divided by shortest proper
period in the comparison. Let G at A bound the greatest possible
proper time between its first two endpoints divided by the duration
on A. Use the last two endpoints for G at B. Write a and b for the
two shortest periods. Then

    G_A H_A x a > y b       G_B H_B w b > z a
    G_A H_A G_B H_B > R.

The strict margin comes from positive dwell. Allowing instantaneous
local progression changes > to ≥. No equality between the two clock
rates, assumption about silent paths or flat chart enters this step.
If the two outer segments maximize proper time, at least one of the
two stations in the second experiment must have a period ratio above
√12. If each keeps a steady rate, at least one outer segment instead
falls short of maximum aging by a factor above √12. With unrestricted
motion the comparison alone cannot assign either period.

## 1 · Why the count ratio stops at twelve

Use ordinary alternating service with no further funding from the
first sending visit through the last receipt. Deposits before that
visit are allowed. Each station pays cyclically through three doors,
at most once per door per visit. Each intake has at most three units.
The spendable balance after a visit therefore cannot increase from
one visit to the next. The resident is excluded throughout.

Consider just the outward and return payments. Count the consecutive
visits of B starting with its response to the intake containing the
outward payment and ending with its return visit. Let q be the
number of payments to A in these visits, including the selected
return. Then q ≤ x. There were at least y+1 arrivals in the intakes
for these visits. By balance monotonicity B paid at least that many
units. A cyclic list with q occurrences of the door to A has length
at most 3q+2. Hence

    y + 1 ≤ payments by B ≤ 3q + 2 ≤ 3x + 2.

There are two restrictions on the exceptional case y = 3x+1.

1. B has no spendable balance left after the return visit.
   Equality requires exactly 3q+2 issues and unchanged balance. If
   the final balance were positive, every visit would have paid three,
   impossible for this total.
2. A must have had spendable balance left after its first sending
   visit. Suppose it cleared. It then clears at every later visit.
   Since q = x, through the selected return A receives only from B.
   Equality requires the two other doors both before the first payment
   to A and after the last. So the last payment to A starts a full
   three-payment visit at B. B had zero carry throughout by equality
   in the balance comparison. That full visit required an incoming
   payment from A in the immediately preceding intake. If this was
   later than the opening payment, A could fund it only by receiving
   from B in the previous visit. By cyclic order that previous payment
   to A was exactly three issues earlier, so it too started a full
   visit. Following this argument backwards, the first payment to A
   would start the very first visit with the opening payment in its
   intake. This contradicts the two required leading issues.

Apply the same argument with roles exchanged to z and w. If y > 3x,
B cleared on the return visit, so z ≤ 3w. If z > 3w then y ≤ 3x.
One factor is at most three and the other at most four. Thus R ≤ 12.

If A clears on the first sending visit and B clears on the return
visit, both factors are at most three. The first example attains nine.
At A the sixth issue leaves one resident from stock two plus five
receipts. At B the seventh issue leaves one from two plus six.
The second example attains twelve with four new units at A. Three
are spent immediately, leaving one available for the next visit.
This sharpness concerns the native count statistic. It gives no
sufficiency claim for a reconstruction with specified motion.
