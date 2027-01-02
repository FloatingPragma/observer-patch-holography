# One clock rule across three openings

**2b · bounded Level 202, seed 1477 · OPH-09, OW-26 and OW-27.**
For observers 7 and 18, the minimum memory of a price in this
test is **one previous entry**. The same table and relative
conversion pass all 5,367 receipt comparisons through pair 302.
Both are retrospective. The frozen conversion misses a further
comparison by predicting a tie. The offset below applies only to
these five runs. [More releases](peer/README.md) break the fit even
with new conversions. In the runs at 33 and 52 the same two sums
require opposite orders. A [different price table](peer/README.md#one-replacement-on-the-49-earlier-runs)
fits the 49 earlier runs. [Peer reports](registered/README.md) recover
the order across the opposite cases.

[Exact reader](transfer_order.py) · [Preparations and tickets](CURVATURE.md)
· [Common conversion test](MEMORY.md) · [Two-table control](SEPARATE.md)

## What one extra payment proves

Use the full earlier books. Let $X_i$ be receipt $i$ at 7 and $Y_j$
receipt $j$ at 18. Sum positive local prices up to each receipt.
Keep prices, origins and each observer's strictly increasing
conversion fixed across all three openings. The conversions may
differ between observers. Only matched ticket paths and local
entries require an order.

The [two-table fit](SEPARATE.md) violates the transfer requirement.
The first 153 entries at 18 coincide. Yet it gives the first
interval at $Y_2,Y_3,Y_4$ a smaller price than the second on A
(5,761,172 versus 7,334,940) and a larger price on B
(7,711,895 versus 5,451,255). There is no deterministic choice
between those answers in that signed prefix. An opening label
would be an extra input.

Even arbitrary separate increasing conversions cannot rescue
one fixed price per current symbol. In symbol order 0 through 5
the prefix counts are

| Opening | At $X_{292}$ | At $Y_{278}$ | Ticket order |
|---|---|---|---|
| Both A | 127,126,126,108,91,93 | 93,92,93,126,81,71 | $X_{292}$ before $Y_{278}$ by pair 88 |
| B | 126,126,126,108,91,93 | 93,92,93,126,81,71 | $Y_{278}$ before $X_{292}$ by pair 87 |

The reading at 18 must be identical, and 7's extra issue on A
can only put its reading later or equal. The required orders
give the opposite strict inequality. This also excludes
nonnegative prices. The argument is about these repeated
preparations with fixed origins. It presupposes no shared time zero.

## One preceding entry suffices

Start both local sums at zero. Pay 2 for each signed symbol,
including the first, with these exceptions for a word of length two
ending at the symbol being counted.

* At 7 pay 4 for 04 or 52, 8 for 05 or 25, 3 for 14 and 5 for 15.
* At 18 pay 6 for 03 or 23, 4 for 05 or 42 and 5 for 13.

The relative conversion $F$ translates 7's sum $x$ into 18's
units $y$. Write $(x,y)$ into a lower list for $Y\to X$, an
upper list for $X\to Y$. For slopes $0<a<b$, define

$$
L(t)=\max_{\rm lower}\{y+\min(a(t-x),b(t-x))\},
\quad
U(t)=\min_{\rm upper}\{y+\max(a(t-x),b(t-x))\}.
$$

Use $F=(L+U)/2$ with $a=1/4$ and $b=9/4$. This freezes a value
even between and beyond the observed sums. The smallest signed gap
in either direction is $1/8$. In particular A has
$F(1933)=1635+1/8<1636$, while B has $F(1928)=1633+7/8>1633$.

## How much variation is required?

Four ticket paths bound the slopes of **every** increasing
relative conversion for these prices.

| Opening and order | Constraint |
|---|---|
| A, $X_{305}\to Y_{294}$ | $F(2029)<1723$ |
| B, $Y_{295}\to X_{305}$ | $F(2031)>1727$ |
| A, $Y_{919}\to X_{850}$ | $F(6020)>5294$ |
| B, $X_{850}\to Y_{920}$ | $F(6023)<5295$ |

One secant slope exceeds 2 and another is below $1/3$. The
largest to smallest slope ratio must exceed **6**. This bound is
sharp for this table. For every lower point $(l,v)$ and upper
point $(u,w)$ the integer check verifies

$$
w-v\ge (u-l)/3\ (u>l),\qquad
v-w\le 2(l-u)\ (l>u),\qquad w>v\ (u=l).
$$

For any $0<a<1/3$ and $b>2$, the lower line with a corner at
$l$ lies strictly below the upper line with a corner at $u$.
Their closest vertical approach is attained between the corners.
Consequently $L<U$ everywhere. Maxima, minima and averaging
preserve secant slopes in $[a,b]$, so the midpoint works for
slopes arbitrarily close to the limits. These constraints apply
to the relative conversion for these local sums. They do not
measure gravitational time dilation.

## The frozen transfer test

Use one additional unit at 0 or 16 on copies of B.
Only the original 5,367 comparisons enter $L,U$. The extra paths
had been described when the rule was fixed. Their signed books
and the numerical test were read separately, so this checks
transfer with known target orders.

| Grant | Required | $x_{98}$ | $F(x_{98})$ | $y_{56}$ | Result |
|---|---|---:|---:|---:|---|
| 0 | $X_{98}\to Y_{56}$ | 484 | 346 | 346 | Tie, fails |
| 16 | $Y_{56}\to X_{98}$ | 486 | 348.25 | 346 | Pass |

On these two runs the 300 comparisons include 294 from the shared
opening and six after the grants. The smallest slack is zero
for $X\to Y$ and $18/8$ for $Y\to X$. The tie above is the only
miss. For the one-parameter family $F+\delta$ the old readings
require $-1/8<\delta<1/8$. **All 5,667 comparisons hold exactly
when $-1/8<\delta<0$**. A shift by $-1/16$ works retrospectively.
It preserves the slope calculation. The lower bound on memory
survives because the original contradiction remains.

Run `python3 -IBS transfer_order.py` and `python3 -IBS separate.py`
for integer checks. The reader reconstructs the two additional
paths from the archived B opening and checks their signed books
against the digest of both native traversals. Fitting a conversion and choosing prices
use the training records. The price table, choice of slopes and
post-test offset are inputs. Independent local duration, signal
travel separated from handling, and a connection between those
durations and a measured gravitational source remain open.
