# A range bound without synchronizing the five stations

**The double that returned to 0 after 264 local writes gives
an upper bound of 132 on the one-way minimum to 572.** Give
the two clocks equal rates and zero offset and the bound
becomes 53. Neither number is a measured radius.

[Plan](CLOCKS_PLAN.md) · [All station legs](returns.json)
· [Reader](ranges.py) · [Certificates](ranges.json)
· [Proof](Range.lean) · [Independent path sums](test_returns.py)

## 1 · Which comparisons enter?

Use the [five neutral Shuttle deliveries](RETURNS.md) separately.
Home 0 and 1279 agree on all 35 legs of identifiable signs.
A leg connects a departure close at one of the five stations
to the next visit at another station. Each active write counts
$\pi/(6\log 3)$ at its origin. Use only the two station events
of each leg for the range bounds. Intermediate visits away from
the stations, comparisons with other homes and field arrivals
would impose additional conditions under a physical model.

## 2a · A reference clock at home 0

On 1020040 the same positive sign travels from 0 at 3155 to
572 at 3366 and back to 0 at 3419. No other visit to a station
intervenes. The elapsed time at 0 is its own difference 264.
Suppose both stations are stationary, their reciprocal minimum
one-way travel time is $D$ in 0's reference units and the
carrier cannot beat this time. Then $2D\le264$. No alignment
of the clock at 572 is needed for this inference.

For a turnaround with two distinct visits at the other station,
the interval there is positive on any strictly increasing clock.
If $r$ is the return interval and $s$ the intermediate interval
on the remote clock, then $2D<r$ when $s>0$. At equal rates,
$2D\le r-s$. Departure and return can involve a very slow or
wandering carrier. They provide no positive lower bound.

## 2b · Use the entire collection of station legs

Assume equal fixed rates and add an unknown constant $b_i$ to
the local labels of station $i$. The units are travel times in
reference writes. A static symmetric distance satisfying the
triangle inequality must obey, for each leg $i@s\to j@t$,

$$
D_{ij}\le L+b_j-b_i,\qquad L=t-s .
$$

The recorded label difference $L$ is a coefficient of this
inequality. It is an elapsed time only after the offsets have
been applied. Let $F$ be the smallest directed sum of these
coefficients from A to B and $R$ the smallest in reverse.
Different legs of a sum can come from different signs and
different periods. This composes inequalities for stationary
distances. It need not trace a single travelling message.

The offsets cancel, giving $2D_{AB}\le F+R$. With known zero
offsets the shortest **undirected** sum suffices, since then
each inequality applies in both directions. The table covers
every pair with a finite bound at unknown offsets. The other
pairs, including all ten on 919006, have no finite bound at
unknown offsets under these assumptions.

| Start | A, B | Forward | Reverse | Upper bound | Zero offsets |
|---|---|---:|---:|---:|---:|
| 717002 | 572, 1204 | 69 | 15 | 42 | 15 |
| 818010 | 572, 1204 | 40 | 47 | 43.5 | 40 |
| 1020040 | 0, 654 | 607 | 221 | 414 | 221 |
| 1020040 | 0, 572 | 211 | 53 | 132 | 53 |
| 1020040 | 0, 1204 | 717 | 111 | 414 | 111 |
| 1020040 | 654, 572 | 168 | 396 | 282 | 168 |
| 1020040 | 654, 1204 | 110 | 454 | 282 | 110 |
| 1020040 | 572, 1204 | 506 | 58 | 282 | 58 |
| 1130007 | 0, 572 | 83 | 136 | 109.5 | 83 |
| 1130007 | 0, 1204 | 92 | 168 | 130 | 92 |
| 1130007 | 572, 1204 | 9 | 32 | 20.5 | 9 |

### Why the upper bounds are sharp

For a chosen pair take $g_i$ to be the shortest directed sum
from A to $i$ and $h_i$ that from B. Substitute a common
constant larger than every finite shortest sum wherever
unreachable. Each observed leg obeys both $g_j-g_i\le L$ and
$h_j-h_i\le L$. Every $L$ in the reports is positive. There
can be no edge from a reachable to an unreachable station.

Set $x_i=(g_i-h_i)/2$ on a line and $b_i=-(g_i+h_i)/2$.
The [finite proof](Range.lean) gives
$|x_j-x_i|\le L+b_j-b_i$ for every leg and
$|x_A-x_B|=(F+R)/2$ for finite $F,R$. With one missing path
the constant may increase without bound. For aligned clocks,
take the undirected distance from A as the line coordinate.
The archived integer witnesses use doubled units for unknown
offsets. A different assignment can realize each pair's bound.

Some stations may coincide in a witness. If distinct locations
are required, mix the coordinates and offsets with an arbitrarily
small fraction of a strictly feasible distinct line placement
at zero offsets. This preserves the inequalities by convexity.
Avoid the finitely many mixing fractions giving a coincidence.
The bound remains the sharp supremum.

### Do the signs always take the shortest time?

No. On 1020040 a positive sign goes from 0 to 1019 in label
difference 189. Another passage in the same direction has
difference 57. A constant relative offset adds equally to both.
Likewise 1204 to 572 gives 15 and 135 on 717002, and 32 and
61 on 1130007. These discrepancies rule out universal minimum
travel on those histories. On 818010 and 919006 a static line
with the certified offsets allows every observed leg to attain
its minimum. Both surveys have only two legs each.

All five surveys allow slower transport on distinct stations
in a tiny line segment or in a configuration spanning three
spatial dimensions. Both constructions in [the certificates](ranges.json)
can shrink arbitrarily at fixed offsets of zero. Thus these
endpoint comparisons identify neither a spatial dimension
nor a change of scale or gravitational delay.
