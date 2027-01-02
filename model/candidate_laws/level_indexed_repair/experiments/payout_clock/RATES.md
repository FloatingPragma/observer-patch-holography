# Can two local clocks keep the same exchange rate?

**2b · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
An observer counts a receipt and learns how far the other observer's
count has advanced. How much should each advance cost relative to one
receipt? If both observers use the same fixed additive rule, only
**equal weights** can work over arbitrarily large purchases in this
family. In one finite purchase the price must lie between 0.995 and
1.006. Even exact agreement here leaves two different predictions
for a third observer. The final law remains open.

[Plan](RATES_PLAN.md) · [Native records](rates.json.gz) · [Calculation](rates.py)

## Six comparisons

After first clearance on command one, zero shift and route, thresholds
113 and 118, fund 8 and 23 once. No other station gets a grant.
Use both receipt priorities separately. Let $X_i$ be receipt $i$ at
19 and $Y_j$ receipt $j$ at 40, counted from the purchase. Let $x_i$
be the mark of 40 at $X_i$ less 122 and $y_j$ the mark of 19 at
$Y_j$ less 121. The subtractions use the opening counts to identify
the other station's receipts when comparing books. For local
differences each station need only subtract its own first received
mark. In these purchases $x_1=y_1=-1$. Retain the raw differences.

Test dates $P_i=i+t x_i$ and $R_j=j+t y_j$. Use units of one receipt
at 40 and allow **any** gain $\lambda>0$ and origin $h$ for 19,
fresh in each purchase but constant within it. A positive $x_i$
means $Y_{x_i}$ precedes $X_i$. A positive $y_j$ means $X_{y_j}$
precedes $Y_j$. The reader traces these paths independently through
the eight signed books. The latest reachable opposite receipt equals
the positive part of the mark in every case. The test dates only
the two chains of receipts. Any undated events fit in the gaps if
each dated event strictly follows all its dated ancestors.

For a receipt at 19 with $x_i>0$ we need $h>R_{x_i}-\lambda P_i$.
At 40 with $y_j>0$ we need $h<R_j-\lambda P_{y_j}$. Together,

```math
\lambda(P_i-P_{y_j})>R_{x_i}-R_j.
```

Here are the six [planned](RATES_PLAN.md) comparisons for grants
15600 and 3900. Each row gives the two dated receipts and both marks.
Take each of the first three rows with each of the last three.

| Later station | $i$ | $x_i$ | $j$ | $y_j$ |
|---|---:|---:|---:|---:|
| 19 | 10 | 7 | 7 | 5 |
| 19 | 2338 | 2335 | 2335 | 2333 |
| 19 | 8538 | 3148 | 3148 | 8531 |
| 40 | 5 | 1 | 7 | 5 |
| 40 | 2333 | 2329 | 2335 | 2333 |
| 40 | 8450 | 3136 | 3138 | 8450 |

At $t=19/20$ these require $\lambda>45396/45503$ and
$\lambda<132283/137459$. At $77/79$ they require
$\lambda>363168/364025$ and $\lambda<534446/544525$.
Both intersections are empty. These prices came from a
[different comparison](CONVERSION.md). The added hypothesis here
is their use at **both** endpoints.

For any $t\ge0$, rows two and four give a lower bound while rows
two and six give an upper bound. Rows three and five, then one
and five, give another such pair. Hence

```math
\frac{2328+2328t}{2333+2334t}<\frac{803+6117t}{6112+801t},
\qquad
\frac{813+6198t}{6205+819t}<\frac{2328+2328t}{2323+2322t}.
```

Cross multiplication requires both
$12355337-51699t-12412350t^2$ and
$-12556641-66132t+12485124t^2$ to be negative.
The first is positive through 0.995 and the second is positive
from 1.006 onward. This is a necessary interval. At $t=1$ the
reader checks **every** comparison with $\lambda=1,h=0$.

## How robust is the failure?

| Grants at 8 and 23 | Receipts at 19 and 40 | Both earlier prices |
|---|---|---|
| 7800 and 1950 | 4275 and 1575 | Fail |
| 15600 and 3900 | 8550 and 3150 | Fail |
| 4875 each | 2925 each | Pass |
| 9750 each | 5850 each | Pass |

Exchanging unequal grants exchanges the totals and preserves the
failure. Both priorities agree. In the equal cases the earlier prices
fit all comparisons at unit gain and zero offset. For unequal grants
allow **each converted date** an arbitrary error of at most $e$ in
40's receipt units. Subtract $4e$ from the right side of the paired
inequality to relax it. The contradiction survives $e=4$ on the
smaller purchases and $e=10$ on the larger ones, both ways round.
These are deterministic tolerances. The marks themselves are integers.

## Why the law forces reciprocal weights in this class

Consider the same eight stations and alternating payment service
with arbitrary finite grants at 8 and 23 and no register overflow.
This extends the arithmetic of the service beyond the finite tests.
Allow different fixed nonnegative prices $a$ at 19 and $b$ at 40.
For the family $(4N,N)$ a stationary comparison for unbounded $N$
is possible **if and only if** $ab=1$.

**Totals.** Write $d$ for issues and $g$ for grants by worker,
$B$ for the working adjacency matrix divided by three. Cyclic
payout sends one third of each worker's issues to each door with
error at most $2/3$. The reserve stays at one or more. Clearance
is finite. Otherwise a worker issues infinitely often and so does
every neighbour, including workers that pay collectors, exhausting
finite funding. At clearance each reserve is one again. Thus

```math
(I-B)d=g+\epsilon,\qquad
|\epsilon_u|\le 2\deg(u)/3
```

where degree counts working contacts. In order 19, 8, 21, 38, 23,
10, 3, 40 the rows below, divided by 130, multiply $I-B$ to the
unit rows for 19 and 40 respectively.

```text
153  69  27  12   9  12  27    3
  3   9  12  27  69  27  12  153
```

Each row gives error at most $14/5$. These endpoints receive no
grant, so their issues equal their receipts. In particular the
terminal totals $L,R$ differ from $57N/26,21N/26$ by at most $14/5$.

**Comparing intervals.** Take a prefix ending when both 8 and 23
have had $K=\lfloor N/3\rfloor$ visits. Both pay three every visit
up to there, so each endpoint has received $K$ payments. Neither
this prefix nor clearance needs a physical date. We use only paths
between receipts.

At either prefix count pair $(A,B')=(K,K)$ or $(L,R)$,
$x_A=B'+O(1)$ and $y_{B'}=A+O(1)$. Indeed the
[delivery bound](MEMORY.md#why-five-bits-suffice) applies in each
direction. Interchanging ends preserves the two paths and the proof
uses only cyclic service. At a cut the latest opposite count lags
by at most 34, since at most one new receipt occurs per half-service.
Each mark advances by at most 30 after clipping at zero. Thus also
$y_{x_A}=A+O(1)$ and $x_{y_{B'}}=B'+O(1)$. The constants are
independent of funding. Use the same argument at the fixed initial
prefix of 70 visits each, for sufficiently large $N$.

The two strict comparisons there bound $|h|$ by a constant times
$1+\lambda$. At the other two prefixes they now give

```math
\lambda(A+aB')=B'+bA+O(1+\lambda).
```

The equal prefix first bounds $\lambda$ above and away from zero,
then gives $\lambda\to(1+b)/(1+a)$. At clearance divide by $N$
and substitute. The unequal limiting totals give
$(57-21)(1-ab)=0$.

**Converse.** Set $\lambda=b$ and $h=0$. Both dates are now
$b$ times the latest known count at 19 plus the latest known count
at 40 in the common comparison coordinates. Along a path neither
count goes backwards and the receiving station advances its own
count strictly. This works even when an initial mark predates the
cut. For one common price the only solution is $a=b=1$.

The class matters. For example, adding the larger of the two known
counts to their sum also respects every path. Causal order has
selected neither an oscillator nor a proper time.

## A third clock can still disagree

Transfer the equal weights to the [earlier purchases](README.md)
at grants 5150 and 5153. This extra test followed acquisition.
Use ninths of a receipt unit and assign dates $9P_i-17$ and $9R_j$
at the endpoints. Try two assignments at 23.

* Start at $-37$. Add 37 per receipt from 40 and one per other posting.
* Date launch completion $j$ at $9R_j-4$ using its local count
  and carried mark. Leave intermediate postings free.

Both extend to the order of the eight books in O, X and Y at both
priorities. The reader propagates the greatest dated ancestor, checking
strict order whenever another fixed date occurs. In O the first
assignment gives $D=7/9$ and the second gives $1/6$ at the same
[three stops](README.md#which-duration-to-measure). More generally
the [raw bound](CONVERSION.md#three-stops-with-no-supplied-mark-reference)
at $p=q=1$ forces $D>3/5$ or $D>2/3$ respectively under signed
entry pricing. Those bounds use 23 and 40 alone.

**What an origin comparison buys.** With the gain fixed at one,
let the date of the first receipt at 19 be $h$ relative to the first
at 40, back in whole receipt units. In X, posting 14 at 23 sends
payment three to 40, so it precedes date 2. Posting 15 receives from
38 after the second receipt at 19, dated $3+h$. But a receipt from
38 also occurs at posting seven, after the first reply and before
payment two arrives at 40 at date 1. A fixed positive price $x$ for
that receipt therefore satisfies $1+h<x<1$. If an independent
comparison places $h\ge0$, this entire signed price class fails.
The marked assignment still fits at $h=0$. The signed paths alone
do not establish that alignment.

**Transfer controls.** Keeping the original offset of $-17$ ninths,
both assignments work at 5140 each. At 6151 and 5153 only the marked
assignment in X survives. At 5150 and 6147 neither works. Setting
the offset to zero lets the marked assignment pass all nine purchases.
The reader checks through the last launch in each case. An assignment
that fails with one offset need not fail at another.

Run `python -IBS rates.py` here. With the native service run
`python -IB acquire.py --rates` for both traversals. The SHA-256
of the decompressed archive is
`686cba2615f1bc654d3f07f2458f16024447fb02fe9fffe3ac120a34a79f0fc7`.
