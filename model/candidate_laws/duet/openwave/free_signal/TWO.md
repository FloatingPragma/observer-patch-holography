# Two local readings predict the other observers

On the four specified openings, after settlement home 1 can predict
the two signed sums that home 11 will report. Home 11 can do the reverse.

[Decoder](decode.py) · [Table and trials](decode.json) ·
[Reachability](SETTLEMENT.md) · [Free readings](LATE.md) · [Rare cases](RARE.md)

## 2a · What the reader needs

Start from blank L0 edges. Allow $s,-s,t,-t$ at 0,10,15,6 and singles
elsewhere, for unknown $s,t=\pm1$. Supply these four locations,
the instrument orientations and a certificate that the loads are
single and every face sum has magnitude at most two. Home 1 uses only
$d_0,d_5$, the two signed sums in Duet's native orientations.
No journey, price, cancellation pairing or hand label is given.

| $s$ | $t$ | Squared cost | 1 reads $(d_0,d_5)$ | 11 reads $(d_3,d_4)$ | $d_{11}$ at 6 | $d_9$ at 15 |
|---:|---:|---:|---:|---:|---:|---:|
| + | + | 2 | 0, 1 | 0, −1 | 1 | −1 |
| + | + | 8 | 2, −1 | −2, 1 | −1 | 1 |
| + | − | 5 | −1, −2 | 0, −2 | 0 | −2 |
| + | − | 5 | 0, 2 | 1, 2 | 2 | 0 |
| + | − | 8 | 2, 1 | −2, −1 | −1 | 1 |

Reverse both signs to negate all six readings without changing cost.
Each of the middle two columns alone separates all ten rows. For
example, 1 reading $(0,2)$ predicts $(1,2)$ at 11, $(2,2)$ on faces
11,5 at 6 and $(0,2)$ on faces 9,4 at 15. The same lookup predicts
all thirty edge reports, hence the change $1+2ue$ in squared cost
for a hypothetical unit change $u=\pm1$ on an edge of value $e$.
These are quotes at the measured cut. Singles alone cannot launch a
new charged probe.

Across twelve signed face sums, no one sum even decides agreement
of $s,t$. Sixteen pairs decide agreement and four recover everything
in the table. They are (0,4), (0,5), (3,4), (3,5). Only (0,5) and
(3,4) have common participants, respectively 0 and 1, 10 and 11.
This is minimality among individual signed face sums. Each native
face receipt contains five separate edge readings as well.

## 1 · Why the list is complete

Use the [coherent orientations](../calorimeter/README.md#1--calibrating-the-subtraction).
Write $D$ for home incidence and $C$ for the twelve oriented boundaries.
The [regional continuity argument](../REAL_TRANSFER.md#2b--from-edge-responses-to-a-regional-reading)
fixes $De$ as final minus initial loads. Choose a reference $e_*$ with
that divergence by writing the five-step path and immediately cancelling
the two probes. This is only a way to compute a particular solution.

Every other integer solution is $e=e_*+Cm$. Indeed $DC=0$ and the
connected home and dual graphs give ranks 19 and 11. A real solution
for $m$ therefore exists. Along a dual edge the two entries of $m$
differ by an integer. Set $m_0=0$ to make all entries integers.

Let $A$ be icosahedral adjacency, $K=25I+6A+A^2$ and $J$ all ones.
Direct multiplication gives

$$
C^TC=5I-A,\qquad (5I-A)K=120I-10J .
$$

Set $B_i=K_i-K_0$. Then $120m_i=B_i(C^Te-C^Te_*)$.
Stability bounds $|B_i C^Te|\le 2\sum_j|B_{ij}|$. Enumerate just these
integer intervals and check the twelve bounds. There are two solutions
per equal-sign opening and three per opposite-sign opening **before**
any energy or path test. All occur in the independent
[enumeration of allowed repairs](SETTLEMENT.md) at the stated prices.
Almost-sure settlement uses that budget and the ordinary lottery.
The algebraic prediction holds whenever the stipulated cut exists.

## 2b · What the other readers check

On each of 24 unrestricted runs the decoder takes only 1's two sums
and predicts both labels and every individual edge on the two requested
receipts at each of 6, 11 and 15. The reverse decoder starts at 11.
Both agree on every comparison. Faces 5 and 4 are shared with one of
the probes. The two reports at 11 use different faces from those at 1.
These checks on the same histories are dependent.

In a [second replay](DELIVERED.md), each reader starts after receiving
the needed history at its own approved contacts. All 192 sums agree.
The events change in 119 cases. In particular two readers can report
the same face value from different questions. Delivering previous
journal prefixes at approval is a supplied communication protocol.

[Four further histories](RARE.md) force cost eight. Their identical
final prices and unsigned products conceal whether the signs agree.
The signed products at the two probes resolve it. All sums are exact
integers. Independent errors strictly below half a unit per **sum**
would allow unambiguous rounding.

Dropping the four known locations changes the claim. See the
[complete two-pair comparison](CLASS.md). No reading here identifies
an electron, a force as a function of physical range or a metric.
