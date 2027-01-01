# Can three slowly varying receipt clocks agree?

**2b · Level-indexed repair v0.1.** On the [four-payment loop](README.md)
one of the three observers must assign consecutive receipt
intervals differing by a factor greater than **2.6** at
setting (1,3,4) if their
paths maximize proper time. Their rates may drift throughout
the comparison. With repeating gaps the sharp lower limit is
\(1+\sqrt3\), about 2.732. Both statements concern the
interpretation of the books. No energy, quantum clock or
common start enters the bounds.

## What to read

Use setting \((c,s,r)=(1,3,4)\), mask 31, orientation one,
on complete Level 5 and bounded Level 202. On **each** panel
take the first 48 operations at S, C and R. Each row below
lists the receipt positions within a block of six operations.
For block i add \(6i\) to each position, starting with i = 0.

| Reader | Receipts | First two gaps | Gap to first receipt of next block |
| --- | --- | --- | --- |
| S | 1, 3, 4 | \(x_i,y_i\) | \(z_i\) |
| C | 1, 2, 3 | total \(A_i\) | \(U_i\) |
| R | 4, 5, 6 | total \(B_i\) | \(V_i\) |

All gaps are positive elapsed times in the proposed geometry.
Let q be the largest ratio of adjacent receipt gaps, larger
over smaller, at any one of these three readers within the
24 receipts. Compare durations in common units. Each reader
may use its own constant conversion factor because it cancels
from the adjacent ratios. No such factors need be known.
Assume the
matches are causal and the local parts of each detour below
sum to at most G times the outside duration. Maximizing paths
allow G = 1. This is the [geometric premise](README.md#what-unequal-intervals-would-cost)
applied here between particular **receipts**.

The books give the following three routes, shifted as needed
by six operations. Arrows are matched payments.

    S1 < S2 → C1 < C3 < C5 → S3
    C3 < C5 → S3 < S4 < S6 → R4 < R6 < R9 → S7 < S8 → C7
    R6 < R9 → S7 < S8 → C7 < C9 < C11 → S9 < S10 < S12 → R10

Keep only complete receipt gaps inside each path. This yields

$$
 Gx_i\ge A_i,\qquad
 GU_i\ge y_i+B_i,\qquad
 GV_i\ge A_{i+1}+y_{i+1}.
$$

## Eight blocks suffice

The first gap in \(A_i\) follows \(U_{i-1}\), the second
precedes \(U_i\). Hence \(qA_i\ge U_{i-1}+U_i\).
Likewise \(qB_i\ge V_{i-1}+V_i\) and \(qy_i\ge x_i\).
Write \(a=1/(Gq)\). Substituting gives

$$
 U_i\ge a^2(U_{i-1}+U_i)+a(V_{i-1}+V_i),\qquad
 V_i\ge a(1+a)(U_i+U_{i+1}).
$$

The first inequality holds for i = 1 through 5, the second
for i = 0 through 5. Suppose \(Gq\le13/5\). Both right sides
can only decrease upon replacing a by 5/13. Eliminate V
and multiply by \(13^3\). For i = 1 through 5,

$$
 972U_i\ge775U_{i-1}+450U_{i+1}.
$$

Multiply the five inequalities by 7, 9, 8, 5 and 2 in order.
The right side exceeds the left by at least

$$
 171U_1+602U_2+149U_3+290U_4+306U_5>0.
$$

This contradiction proves **Gq > 13/5**. For example, keeping
all adjacent ratios at most two requires some detour to
exceed 1.3 times the corresponding local duration. A measured
rate change could discriminate between geometric descriptions
only with independent evidence about those paths.

## The limit when each reader repeats its three gaps

Suppose each reader's three gaps recur in order. Each may
choose its own period. Dropping indices gives
\(U\ge2a^2U+2aV\) and \(V\ge2a(1+a)U\). Therefore

$$
 0\le 1-6a^2-4a^3=(1+2a)(1-2a-2a^2).
$$

So \(Gq\ge1+\sqrt3\). At G = 1 we can approach this limit
while preserving **all 85 books’ orders** on each panel. Take any
\(p>1+\sqrt3\), a period \(P=p+2\) and

$$
 0<d<\frac{p^2-2p-2}{4p+2}.
$$

Assign these dates to the three receipts in each row, adding
iP for block i.

| Reader | First | Second | Third |
| --- | ---: | ---: | ---: |
| S | 0 | \(2+2d\) | \(p-2d\) |
| C | \(d\) | \(1+d\) | \(2+d\) |
| R | \(p-d\) | \(p+1-d\) | \(p+2-d\) |

C and R have gaps \(1,1,p\). S has gaps
\(2+2d,p-2-4d,2+2d\). Their adjacent ratios are at most p
by the bound on d. In each block the date order is S, all
three C, two S, all three R. This order is independent of p
and d on the given domain.

The [check](receipts.py) extends this order to strictly
increasing dates for every local operation, matched internal
payment and positive clock report from the [matched runs](MARKS.md).
It fixes \(p=11/4,\ d=3/800\) and places all other operations
by propagating lower bounds in causal order. That gives 4,724
dates on Level 5 and 4,845 on bounded 202. Any other allowed
p and d follow by increasing piecewise linear interpolation
between the 72 assigned dates and extension at the ends.
Taking differences on this line satisfies G = 1 because all
the omitted path segments have nonnegative duration.

## Changing only the intake order

On complete Level 5 the original train has \((c,s,r)=(2,4,6)\).
It allows exactly equal receipt intervals in a common unit.
On bounded Level 202 the original train has \((1,3,4)\).
The [other priority lists](PLAN.md) put the same payments in
a different order within an intake. Both panels then give
**the same answer at each fixed order**. The different original
results cannot by themselves identify a dependence on scale.

Suppose the triples repeat, G = 1 and handling takes positive
time. The readers may have different periods. The sharp results
for the first 48 operations per reader are

| Order, taking the first applicable row | Number | Infimum of q | Attained |
| --- | ---: | ---: | --- |
| (1,3,4) | 1 | \(1+\sqrt3\) | No |
| \(c+s<5\) or \(r=4\) | 7 | 2 | No |
| \(c+s>5\) and \(r=6\) | 3 | 1 | Yes |
| Remaining orders | 7 | 1 | No |

**Why the lower limits change.** Use the [four matches](README.md)
with the actual arrival positions. The first \(m=s-2\) gaps at S
enclose the last \(a=3-c\) within-block gaps at C. From C3 to
the next Cc the other \(3-a\) gaps at C enclose the remaining
\(3-m\) gaps at S. For the R comparison use S4 to the next S1,
so \(m=1\) and \(a=6-r\). From R6 to the next Rr the other
R gaps enclose the first two gaps of the next S block.

Write X, Y for the indicated S span and its complement and
A, U for the other reader's inner span and its complement.
For \(a>0\), \(X>A\) and \(U>Y\), hence \(X/Y>A/U\).
Equal gaps would give the ratios \(m/(3-m)\) and \(a/(3-a)\).
They work only if \(m>a\) in **both** comparisons.

If \(m=1,a=2\), the three gaps at each reader differ pairwise
by at most q because the triple repeats. Thus
\(q/2\ge X/Y>A/U\ge 2/q\), forcing \(q>2\).
When both comparisons have this form, the joint bound above
applies. Its limiting equality would require \(Gx=A\), which
the positive handling on the first path excludes.

**How to approach the limits.** For the 17 orders other than
(1,3,4), put L = 2 if \(c+s<5\) and 1 otherwise. Put H = 2
if \(r=4\) and 1 otherwise. Choose a small positive e. Set
\(d=0\) in the three attainable cases and \(d=2e\) elsewhere.
Use period \(L+1+H+2d\) at all three readers.

* Give S1, S3 and S4 the dates \(0,L+d,L+1+d\).
* Put C3 at the date of Ss minus e. Space C1, C2 and C3 one unit apart.
* Put Rr at the date of S4 plus e. Space R4, R5 and R6 one unit apart.

The three S gaps are \(L+d,1,H+d\). C and R each have two
unit gaps and a third equal to the period minus two. At most
one of L and H is two. This yields exactly the limits in the
table as e decreases to zero.

For every order [the checker](receipts.py) compares the books
with the original train and includes all recorded matches and
positive reports. It compares dates by constant term first,
then coefficient of e. There are finitely many comparisons,
so the strict orders hold together for all sufficiently small
positive e. Every dated receipt comes strictly after the latest
dated receipt in its recorded past. The undated operations fit
between the anchors in any compatible order. This proves
feasibility for the order test, leaving instrument calibration open.

## A different choice of tick survives

Mark only the first receipt in each uninterrupted run of
receipts. Give the same nine positions, in the order above,
dates 0, 1, 2, 3, 5, 6, 7, 8, 9 and repeat after ten.
At (1,3,4) the same interpolation works. S marks 0 and 5, C marks 1
and R marks 7. Each reader now has exactly equal intervals
between its marks, five units for S and ten for C and R.
The individual receipts within each run
still have different dates. The obstruction concerns a clock
that assigns comparable intervals to **every** receipt.

The line is an order witness. It supplies neither a measured
global clock nor a reconstructed spacetime. The sharp limit
uses repetition only over the selected 24 receipts. The
[calculation allowing drift](DRIFT.md) narrows the limit at
(1,3,4) to between 2.7165368 and 2.7165369, and covers the
other 17 orders. The final law remains open.

Run `python -IBS receipts.py` in this directory.
