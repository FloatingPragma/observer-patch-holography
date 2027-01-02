# Can eight purchases distinguish two clock rates?

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** The signed
orders and delivered marks admit **any positive rate ratios** between 19
and 40 on these eight purchases, even with dates chosen from earlier
local marks and first and last receipts aligned. There is a cost. On
two purchases the square-root proposal requires more than **97-fold**
variation between gaps at 19, even with free origins, if identical local
histories give identical local intervals. A constant ratio admits a
witness with gaps from 1 to 16.

Use the [four corners and two doublings](CROSSED.md#a-test-of-the-common-zero)
from the [original](crossed.json.gz) and [follow-up](crossed_extra.json.gz)
books. On separate copies from first clearance use command, shift and route
zero, thresholds 113 and 118. The grants below go to 3, 10, 8 and 23 in
that order. Test each intake priority separately.

| Receipts at 19, 40 | Grants |
|---|---|
| 192, 192 | 400, 400, 120, 120 |
| 192, 264 | 280, 280, 162, 318 |
| 264, 192 | 280, 280, 318, 162 |
| 264, 264 | 160, 160, 360, 360 |
| 72, 240 | 0, 0, 78, 442 |
| 144, 480 | 0, 0, 156, 884 |
| 240, 72 | 0, 0, 442, 78 |
| 480, 144 | 0, 0, 884, 156 |

## A comparison with free origins

Compare $(144,480)$ with $(480,144)$. Until receipt 94 at 19 and 93 at
40 inclusive, each observer has the same signed prefix and delivered
marks on the two purchases. Assume the same local elapsed intervals
through those prefixes. This could fail for an extra clock sensitive to
the preparation. Let $a_i$ be dates at 19 and $b_i$ dates at 40 in the
following lists, indexed from zero.

| Observer | Receipt numbers |
|---|---|
| 19 | 2, 10, 18, 28, 36, 46, 54, 64, 72, 82, 90 |
| 40 | 7, 15, 25, 33, 43, 51, 61, 69, 79, 87 |

On both purchases the paths put each $b_i$ after $a_i$ and before
$a_{i+1}$. Suppose comparison is affine on each purchase, converting
19's dates into 40's by $a\mapsto s a+c$. Each purchase may have its
own origin and positive rate. Let $q$ be the larger rate divided by
the smaller. The square-root proposal gives $q=10/3$ even with fixed
unequal station gains.

Take $D_j=a_{6+j}-a_{4-j}$ for $j=0,\ldots,4$. For $j<4$ the same
interval $b_{6+j}-b_{3-j}$ exceeds $sD_j$ and lies below $sD_{j+1}$
on each purchase. Hence $D_{j+1}>qD_j$. In particular

$$
 (a_1-a_0)+(a_{10}-a_9)=D_4-D_3>(q-1)q^3D_0.
$$

**An independent timer at 19 could test just three spans.** The sum
of spans 2 to 10 and 82 to 90 must exceed $7000/81$ times the span
36 to 54. The sum covers 16 gaps and the middle covers 18. Thus the
largest gap divided by the smallest must exceed $875/9$. No elapsed
time per posting enters that bound.

If the two first receipts are also aligned, set each to zero. The same
paths give $a_{i+1}>qa_i$, so $a_{10}-a_9>(q-1)q^8a_1$. These are
eight gaps against nine from the first receipt. The required spread
then exceeds **40,009**.

## Why the orders alone allow every ratio

For each receipt use a key consisting of the station, the local receipt
number and the last two peer marks **before** that receipt, using fewer
at the beginning. A table of dates by key gives identical local dates
when only these past inputs agree. Fit the table retrospectively across
the eight purchases.

Join each receipt to its successor. For a delivered peer count j after
subtracting that peer's opening count (121 at 19, 122 at 40), draw an
edge from peer receipt j if positive. [Tracing the signed paths](two_returns.py)
confirms this is the latest peer receipt in the past of each receipt,
taking older reports as zero. Identifying equal keys across purchases
gives 2,409 vertices from 3,696 receipts. The graph is acyclic. Longest
path ranks r starting at 1 reach 486. The first receipts have rank 1.
All 16 last keys are distinct with no outgoing edges.

Choose any desired last dates $T_{19},T_{40}>1$ per purchase. Take B
greater than 1 and every ratio of these two dates in either order. At
each nonterminal key assign local date

$$
 B^{r-500}-B^{1-500}.
$$

Along any edge between positive nonterminal dates the later date is at
least B times the earlier. Dividing each date by its own station's T
therefore preserves strict order. First dates are zero and last dates
become 1. All remaining signed postings can be inserted in order between
dated ancestors and descendants, with room before and after as needed.
No other station's durations or message delays are fixed. This is an
existence argument for the selected purchases only.

## Smaller explicit witnesses

The [exact replay](cross_dates.py) also constructs integer dates except
at the last receipts. Use station weights $n=1$ throughout or use each
station's total receipt count. For an edge from x to y take the smallest
integer strictly above $t_x\sqrt{n_y/n_x}$. Use the largest such bound
over predecessors and purchases at each key, starting at zero. Lift the
two last dates on each purchase to $m\sqrt n$ with one common integer
m large enough to exceed both lower dates in their respective units.
They have no successors. The replay checks all inequalities by squaring.

With constant weights every local gap lies between 1 and 16. With count
weights they lie between 1 and 739,334. These are feasible examples.
The tables were learned from the tests themselves. Neither the order nor
the tables measure proper time. The comparison still needs evidence of
transfer of local intervals and an independent bound on the three spans.

Run **python3 -IBS cross_dates.py**.
